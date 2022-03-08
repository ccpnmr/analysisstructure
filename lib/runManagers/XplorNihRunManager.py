"""
A class for managing xplor_nih Structure calculation Run's

IN_PROGRESS
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2022"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license",
               )
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y"
                 )
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2022-03-08 14:47:07 +0000 (Tue, March 08, 2022) $"
__version__ = "$Revision: 3.1.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: geertenv $"
__date__ = "$Date: 2020-02-10 10:28:41 +0000 (Thu, February 10, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================

import os
import shutil
import argparse
import string
import sys
import pathlib
import re
from pynmrstar import Entry, Saveframe, Loop
from datetime import datetime

from distutils.dir_util import copy_tree

from ccpn.util.traits.CcpNmrTraits import \
    Unicode, Dict, List, V3ObjectList, V3Object, Bool, CPath, Int
from ccpn.util.Logging import getLogger
from ccpn.util.Path import aPath, Path

from ccpn.AnalysisStructure.lib.runManagers.RunManagerABC import RunManagerABC
from ccpn.framework.Preferences import getPreferences, \
    XPLOR_NIH_PATH, TALOS_PATH, CYANA_PATH, ARIA_PATH

from ccpn.core.lib.ContextManagers import undoBlockWithoutSideBar, notificationEchoBlocking


class XplorNihRunManager(RunManagerABC):
    """
    Class that maintains xplor_nih structure calculation functionality
    """
    _RUN_TYPE = 'xplor_nih'

    # xplor_nih-specific

    # cleaning up and violation analysis
    nefViolationPath = CPath(allow_none=True, default_value=None).tag(
                                            info='The (relative) path of the violation file in Nef format'
    )

    cleanupDone = Bool(default_value=False).tag(info='flag to indicate if cleanup has been done'
    )

    violationDone = Bool(default_value=False).tag(info='flag to indicate if violation analysis has been done'
    )

    ensembleDone = Bool(default_value=False).tag(info='flag to indicate if ensemble has been generated'
    )

    useParallel = Bool(default_value=False).tag(info='flag to indicate if parallel mode of xplor should be used'
    )

    numberOfCores = Int(default_value=20).tag(info='number of cores for xplor calculations if useParallel is True'
    )


    # program-defs; don't save these to json
    _xplorPath = CPath(allow_none=True, default_value=None).tag(
                                     info='The path of the xplor_nih executable; typically set from preferences',
                                     saveToJson=False
     )

    _talosnPath = CPath(allow_none=True, default_value=None).tag(
                                      info='The path of the talosn executable; typically set from preferences',
                                      saveToJson=False
     )


    def __init__(self, project, xplorPath = None, talosnPath=None, **kwds):
        """
        :param project: the project instance
        :param xplorPath: optionally: the path to xplor installation; (default taken from preferences)
        :param talosnPath: optionally: the path to talosN installation; (default taken from preferences)
        """
        super().__init__(project=project, **kwds)

        #TODO: check for minimal xplor version

        #xplor_nih specific
        if xplorPath is None and \
            (_path := getPreferences().get(XPLOR_NIH_PATH)) is not None and \
            len(_path) > 0:

            xplorPath = _path

        self._xplorPath = aPath(xplorPath)
        if not self._xplorPath.exists():
            getLogger().warning('xplor_nih executable not found at "%s"' % self._xplorPath)
        if self._xplorPath.exists() and not self._xplorFilesDirectory.exists():
            getLogger().warning('xplor_nih Nef files directory not found at "%s"' % self._xplorFilesDirectory)

        # Path for TalosN executable (depending where the calculation is run).
        if talosnPath is None and \
            (_path := getPreferences().get(TALOS_PATH)) is not None and \
            len(_path) > 0:

            talosnPath = _path

        self._talosnPath = aPath(talosnPath)
        if not self._talosnPath.exists():
            getLogger().warning('TalosN executable not found at "%s"' % self._talosnPath)

    @property
    def _xplorRootDirectory(self):
        """:return the xplor root directory; or None if self._xplorPath is undefined
        """
        if self._xplorPath is None:
            return None
        else:
            return self._xplorPath.parent.parent

    @property
    def _xplorFilesDirectory(self):
        """:return the xplorNef files directory; or None if self._xplorPath is undefined
        """
        if self._xplorPath is None:
            return None
        else:
            return self._xplorRootDirectory /  'eginput' / 'pasd' / 'nef'

    @property
    def _xplorBinDirectory(self):
        """:return the xplor bin directory; or None if self._xplorPath is undefined
        """
        if self._xplorPath is None:
            return None
        else:
            return self._xplorRootDirectory /  'bin'

    @property
    def _ens2pdb(self):
        """:return the end2pdb script; or None if self._xplorPath is undefined
        """
        if self._xplorPath is None:
            return None
        else:
            return self._xplorBinDirectory / 'ens2pdb'

    @property
    def _spectrumNames1(self) -> str:
        """:return a string with the spectrum names corresponding to the current peakLists
        Used for generating the xplor-script
        """
        _spectrumNames = [pl.spectrum.name for pl in self.peakLists]
        # convert to a single string of names
        return ' '.join(_spectrumNames)


    @property
    def _spectrumNames(self) -> str:
        """:return a string with the spectrum names corresponding to the current peakLists
        Used for generating the xplor-script
        """
        _spectrumNames = [pl.spectrum.name+'`'+str(pl.serial)+'`' for pl in self.peakLists]
        # convert to a single string of names
        # print(_spectrumNames)
        return ' '.join(_spectrumNames)

    def restoreState(self, runPath=None):
        """Restore the settings from json-file in directory runPath
        (defaults to the directory defined by current settings).

        :param runPath: the path to the directory
        """
        super().restoreState(runPath=runPath)
        # patch to check if calculation was done; look for 'fold' files (or directory)
        self.calculationDone = self.calculationDone or (len(list(self.runPath.glob('fold*'))) > 0)

    #-------------------------------------------------------------------------------

    def setupCalculation(self, useTimeStamp) -> Path:
        """This sets up the xplor_nih structure calculation;
        :return The absolute path to the run directory
        """
        logger = getLogger()

        if self._xplorPath is None:
            raise RuntimeError('Undefined xplor_nih path')

        if self._talosnPath is None:
            raise RuntimeError('Undefined talosN path')

        # Create a new directory with a time stamp
        _runPath = self.fetchDirectory(useTimeStamp=useTimeStamp)

        # step 1; create the Nef input file
        _nefInputPath = self.writeNefInputFile()

        # step 2; copy files from xplor_nih directory to the working directory
        if self._xplorFilesDirectory.exists():
            copy_tree(self._xplorFilesDirectory.asString(), self.runPath.asString())
        else:
            logger.warning('Directory "%s" does not exists, cannot copy template files' % self._xplorFilesDirectory)

        # step 3: write xplor_nih scipt
        _xplorScript = self._writeXplorScript()
        logger.debug('Created script "%s"' % _xplorScript)

        # step 4: write the talosN script
        _talosScript = self._writeTalosScript()
        logger.debug('Created script "%s"' % _talosScript)

        logger.info('Setup calculation directory %s; please execute in script in terminal' % self.runPath)
        self.setupDone = True

        return _runPath

    def processCalculation(self):
        """Process the resulting Xplor-generated files;
        includes cleanup, violation analysis and ensemble generation
        """
        if not self.setupDone:
           raise RuntimeError('Setup was not done')

        if not self.calculationDone:
           raise RuntimeError('Calculation was not done')

        # do whatever is needed
        if not self.cleanupDone:
            self._cleanupXplor()

        if not self.ensembleDone:
            self._makeEnsemble()

    #-------------------------------------------------------------------------------
    # Helper code
    #-------------------------------------------------------------------------------

    def _cleanupXplor(self):
        """Cleans up the xplor files; puts in more structured directories
        """

        pass2 = self.runPath.fetchDir('pass2')
        for path in self.runPath.glob('pass2_*'):
            newPath = pass2 / path.name
            path.rename(newPath)

        pass3 = self.runPath.fetchDir('pass3')
        for path in self.runPath.glob('pass3_*'):
            newPath = pass3 / path.name
            path.rename(newPath)

        fold_ = self.runPath.fetchDir('fold')
        for path in self.runPath.glob('fold_*'):
            newPath = fold_ / path.name
            path.rename(newPath)

        xplor_log_ = self.runPath.fetchDir('xplor_log')
        for path in self.runPath.glob('xplor.log'):
            newPath = xplor_log_ / path.name
            path.rename(newPath)

        xplor_scripts_ = self.runPath.fetchDir('xplor_scripts')
        for path in self.runPath.glob('*.py'):
            newPath = xplor_scripts_ / path.name
            path.rename(newPath)
        for path in self.runPath.glob('*.sh'):
            newPath = xplor_scripts_ / path.name
            path.rename(newPath)

        talos_ = self.runPath.fetchDir('talos_files')
        for path in self.runPath.glob('*.tab'):
            newPath = talos_ / path.name
            path.rename(newPath)

        peaks_ = self.runPath.fetchDir('spectra_pass_files')
        for path in self.runPath.glob('*.peaks'):
            newPath = peaks_ / path.name
            path.rename(newPath)
        for path in self.runPath.glob('*Assignments'):
            newPath = peaks_ / path.name
            path.rename(newPath)
        for path in self.runPath.glob('*exceptions'):
            newPath = peaks_ / path.name
            path.rename(newPath)

        self.cleanupDone = True

    def _makeEnsemble(self):
        """Make an ensemble of the output files
        """

        if not self.cleanupDone:
            raise RuntimeError('Trying to make ensemble before cleanup')

        def removeSpaces(txt):
            return ','.join(txt.split())

        statsFileDir = self.runPath.fetchDir('fold')
        statsFile = Path.joinpath(self.runPath, 'fold','fold_##.sa.stats')

        f = open(statsFile)

        start = False

        filenames = []
        fitRMSD = []
        comparisonRMSD = []

        for line in f.readlines():
            if "energy       RMSD       RMSD" in line:
                start = True
                continue
            if start == True:
                lineToRecord = removeSpaces(line).split(',')
                if len(lineToRecord) == 1:
                    start = False
                    continue

                filenames.append(lineToRecord[0])
                fitRMSD.append(lineToRecord[1])
                comparisonRMSD.append(lineToRecord[2])
        f.close()

        pdbFilesNames = ' '.join([str(elem) for elem in filenames])
        os.chdir(statsFileDir)
        # print(os.getcwd())

        command = self._ens2pdb + ' ' + pdbFilesNames + ' > ensemble.pdb'
        # print(command)
        os.system(command)

        if os.path.isdir(os.path.join(statsFileDir, 'highestEnergy')):
            getLogger().warning('Directory Exists')
        else:
            os.mkdir(os.path.join(statsFileDir, 'highestEnergy'))

        if os.path.isdir(os.path.join(statsFileDir, 'lowestEnergy')):
            getLogger().warning('Directory Exists')
        else:
            os.mkdir(os.path.join(statsFileDir, 'lowestEnergy'))

        firstCif = True
        for filename in filenames:

            for ending in ['', '.cif','.viols']:
                if (ending == '.cif') and (firstCif == True):
                    firstCif = False

                    try:
                        os.chdir(statsFileDir)
                        shutil.copy(os.path.join(statsFileDir, filename+ending),
                                  os.path.join(statsFileDir, 'lowestEnergyStructure.cif'))

                        getLogger().info('%s, %s .... created lowestEnergyStructure.cif' % (statsFileDir, filename+ending))
                    except:
                        stringText = 'failed to create lowestEnergyStructure.cif (does the file exist?)'
                        getLogger().warning(stringText)

                try:
                    os.chdir(statsFileDir)
                    os.rename(os.path.join(statsFileDir, filename+ending),
                              os.path.join(statsFileDir, 'lowestEnergy', filename+ending))

                    getLogger().info('%s, %s .... moved' % (statsFileDir, filename+ending))
                    # print(statsFileDir, filename+ending, '.... moved')
                except:
                    stringText = filename + ending + '.... move failed (does the file exist?)'
                    getLogger().warning(stringText)

        os.chdir(statsFileDir)
        # List remining files in directory statsFileDir
        items = os.listdir(".")
        for fileName in items:

            if fileName == 'lowestEnergyStructure.cif':
                # getLogger().debug(fileName)
                continue

            if fileName.endswith(".cif") or \
               fileName.endswith(".sa") or \
               fileName.endswith(".viols") and \
               not fileName.endswith("pdb.viols"):
                os.rename(os.path.join(statsFileDir, fileName), os.path.join(statsFileDir, 'highestEnergy', fileName))

        self.ensembleDone = True

    def _runViolationAnalysisScript(self):
        """Run Garys violation analysis script
        """

        EXIT_ERROR = 1
        parser = None

        def exit_error(msg):

            getLogger().warning(f'ERROR: {msg}; exiting...')
            sys.exit(EXIT_ERROR)

        def read_args():
            global parser
            parser = argparse.ArgumentParser(description='convert xplor nOe violations to NEF')
            parser.add_argument(metavar='<XPLOR>.viols', action='extend', nargs='+', dest='files')
            parser.add_argument('-o', '--output-file', dest='output_file', default=None)
            return parser.parse_args()

        def collapse_name(names, depth=2):

            digit_by_depth = {}

            for target in names:

                for i in range(1, depth + 1):

                    if target[-i].isdigit():
                        digit_by_depth.setdefault(-i, set()).add(target[-i])

                    else:
                        break

            name_list = list(list(names)[0])
            for depth, unique_digits in digit_by_depth.items():
                if len(unique_digits) > 1:
                    name_list[depth] = '%'
            result = ''.join(name_list)

            result = collapse_right_repeated_string(result)
            if 'HN' in result: result = 'H'
            return result

        def collapse_right_repeated_string(target, repeating='%'):

            orig_length = len(target)

            result = target.rstrip(repeating)

            if len(result) < orig_length:
                result = result + repeating

            return result

        def viol_to_nef(file_handle, model, file_path):  # , args):
            in_data = False
            results = {}
            range_split = re.compile('\.\.').split
            for line in file_handle:

                if 'NOE restraints in potential term' in line:
                    restraint_number = None
                    sub_restraint_id = 0
                    pair_number = 0
                    current_selections = None
                    current_fields = None
                    index = 0

                    frame_name = line.split(':')[1].split('(')[0].strip()
                    in_data = True
                    lines = {}
                    results[frame_name] = lines

                    while not line.startswith('-----'):
                        line = next(file_handle)
                    line = next(file_handle)

                if in_data and line.startswith('number of restraints'):
                    in_data = False
                    restraint_number = None
                    pair_number = None
                    index = 0

                if in_data and len(line.strip()) == 0:
                    continue

                if in_data and '-- OR --' in line:
                    sub_restraint_id += 1
                    pair_number = 0
                    continue

                if in_data:
                    line = line.strip()

                    line = _remove_violated_mark_if_present(line)

                    new_restraint_number = _get_id(line, restraint_number)

                    pair_number = 0 if new_restraint_number != restraint_number else pair_number
                    current_pair_number = pair_number
                    pair_number = pair_number + 1

                    sub_restraint_id = 0 if new_restraint_number != restraint_number else sub_restraint_id
                    restraint_number = new_restraint_number
                    line = _remove_id(line)

                    selections = _get_selections(line, 2, current_selections)
                    current_selections = selections
                    line = _remove_selections(line, 2)

                    line = ' '.join(line.split('!'))
                    fields = line.split()
                    if not fields:
                        fields = current_fields
                    current_fields = fields

                    calculated = float(fields[0])
                    min_bound = float(range_split(fields[1])[0])
                    max_bound = float(range_split(fields[1])[1])

                    violation = 0.0
                    if calculated < min_bound:
                        violation = calculated - min_bound
                    elif calculated > max_bound:
                        violation = calculated - max_bound

                    key = (index, model, new_restraint_number, sub_restraint_id, current_pair_number)
                    comment = fields[3]
                    restraint_list = comment.rstrip(string.digits)
                    restraint_identifier = comment[len(restraint_list):]
                    result = {'selection-1': selections[0],
                              'selection-2': selections[1],
                              'probability': '.',
                              'calc': calculated,
                              'min': min_bound,
                              'max': max_bound,
                              'dist': calculated,
                              'viol': violation,
                              'restraint-list': restraint_list,
                              'restraint-number': restraint_identifier,
                              'comment': fields[3],
                              'violation-file': file_path.parts[-1],
                              'structure-file': f'{file_path.stem}.cif'

                              }

                    lines[key] = result
                    index += 1

                    # print(line.strip().split([')','(']))
                    # while((fields:=line.strip().partition(')'))[2:] !=('','')):
                    #     line=fields[-1]
                    #     print(fields)
                    # return
            # args.next_index = index
            return results

        def _get_id(line, current_id):
            putative_id = line.split()[0].strip()

            result = current_id
            if not putative_id.startswith('('):
                result = int(putative_id)

            return result

        def _remove_violated_mark_if_present(line):

            result = line.strip().lstrip('*').strip()
            return result

        def _remove_id(line):
            return line.lstrip('0123456789').strip()

        def _line_active(line):
            fields = line.split()
            return fields[0] != '*'

        def _get_selections(line, count, current_selections):

            results = []
            line = line.strip()
            for i in range(count):
                value, _, line = line.partition(')')
                results.append(value)
                line = line.strip()

            results = [selection.lstrip('(') for selection in results]
            selections = []
            for i, result in enumerate(results):
                selection = []

                if len(result.strip()):
                    selections.append(selection)
                    segid = result[:4]
                    selection.append(segid)
                    result = result[4:]
                    selection.extend(result.split())
                else:
                    selections.append(current_selections[i])

            return selections

        def _remove_selections(line, count):

            line = line.strip()
            for i in range(count):
                value, _, line = line.partition(')')
                line = line.strip()

            return line

        def _collapse_pairs(nef_entries):

            result = {}
            for entry_name, data in nef_entries.items():

                pair_selections = {}
                unique_entry_data = {}

                for i, (key, entry) in enumerate(data.items()):
                    new_key = key[1:-1]

                    pair_selections.setdefault(new_key, []).append((entry['selection-1'], entry['selection-2']))
                    unique_entry_data[new_key] = entry

                new_entry = {}
                for i, (new_key, selection_data) in enumerate(pair_selections.items()):

                    atoms_1 = set()
                    atoms_2 = set()
                    for selection_1, selection_2 in selection_data:
                        atoms_1.add(selection_1[-1])
                        atoms_2.add(selection_2[-1])

                    selection_1 = selection_data[0][0]
                    selection_2 = selection_data[0][1]

                    nef_atom_name_1 = collapse_name(atoms_1)
                    nef_atom_name_2 = collapse_name(atoms_2)

                    selection_1[-1] = nef_atom_name_1
                    selection_2[-1] = nef_atom_name_2

                    unique_entry_data[new_key]['selection-1'] = selection_1
                    unique_entry_data[new_key]['selection-2'] = selection_2

                    new_entry[new_key] = unique_entry_data[new_key]

                result[entry_name] = new_entry

            # ic(result)
            return result

        def data_as_nef(overall_result):

            entry = Entry.from_scratch('default')
            UNUSED = '.'

            for table_name, table_data in overall_result.items():
                table_name = table_name.replace('noe-', '', 1)
                category = "ccpn_distance_restraint_violation_list"
                frame_code = f'{category}_{table_name}'
                frame = Saveframe.from_scratch(frame_code, category)
                entry.add_saveframe(frame)

                frame.add_tag("sf_category", "ccpn_distance_restraint_violation_list")
                frame.add_tag("sf_framecode", frame_code)
                frame.add_tag("nef_spectrum", f"nef_nmr_spectrum_{list(table_data.values())[0]['restraint-list']}")
                frame.add_tag("nef_restraint_list", f"{list(table_data.values())[0]['restraint-list']}")
                frame.add_tag("program", 'Xplor-NIH')
                frame.add_tag("program_version", UNUSED)
                frame.add_tag("protocol", 'marvin/pasd,refine')
                frame.add_tag("protocol_version", UNUSED)
                frame.add_tag("protocol_parameters", UNUSED)

                lp = Loop.from_scratch()

                tags = ('index', 'model_id', 'restraint_id', 'restraint_sub_id',
                        'chain_code_1', 'sequence_code_1', 'residue_name_1', 'atom_name_1',
                        'chain_code_2', 'sequence_code_2', 'residue_name_2', 'atom_name_2',
                        'weight', 'probability', 'lower_limit', 'upper_limit', 'distance', 'violation',
                        'violation_file', 'structure_file', 'structure_index', 'nef_peak_id', 'comment'
                        )

                lp.set_category('_ccpn_distance_restraint_violation')  # category)
                lp.add_tag(tags)

                for index, (indices, line_data) in enumerate(table_data.items()):
                    indices = list(indices)
                    indices = [index, *indices]

                    indices[0] += 1
                    indices[2] += 1
                    indices[3] += 1

                    # TODO: conversion of SEGID to chain ID maybe too crude
                    selection_1 = line_data['selection-1']
                    selection_1[0] = selection_1[0].strip()
                    selection_2 = line_data['selection-2']
                    selection_2[0] = selection_2[0].strip()

                    data = [*indices, *selection_1, *selection_2,
                            1.0, line_data['probability'], line_data['min'], line_data['max'],
                            # GST: this removes trailing rounding errors without loss of accuracy
                            round(line_data['dist'], 10),
                            round(line_data['viol'], 10),
                            line_data['violation-file'], line_data['structure-file'], 1,
                            line_data['restraint-number'], line_data['comment']
                            ]

                    lp.add_data(data)

                frame.add_loop(lp)

            return str(entry)

        def writeViolationsNEF( fileList):
            overall_result = {}
            filename_matcher = re.compile('fold_([0-9]+).sa.viols')

            for name in fileList:
                path = pathlib.Path(Path.joinpath(self.runPath, 'fold' , 'lowestEnergy' , name))

                try:
                    model_number = int(filename_matcher.match(path.parts[-1]).group(1))
                except:
                    exit_error(
                        f"Couldn't find a model number in {path.parts[-1]} using matcher {filename_matcher.pattern}")

                if not path.is_file():
                    exit_error(f'I need an input file, path was {path}')

                with open(path) as fh:
                    entries = viol_to_nef(fh, model_number, path)  # , args)

                    entries = _collapse_pairs(entries)

                    for entry_name, entry in entries.items():
                        overall_result.setdefault(entry_name, {}).update(entry)

            result = data_as_nef(overall_result)

            dateTimeStr = datetime.now().strftime('%Y-%m-%d_%H:%M:%S')

            with open(Path.joinpath(self.runPath , 'violations.nef'), 'w') as fh:

                metaData = """data_default

                save_nef_nmr_meta_data
                _nef_nmr_meta_data.sf_category     nef_nmr_meta_data
                _nef_nmr_meta_data.sf_framecode    nef_nmr_meta_data
                _nef_nmr_meta_data.format_name     nmr_exchange_format
                _nef_nmr_meta_data.format_version  1.1
                _nef_nmr_meta_data.program_name    CCPNprocessXplorNIHCalculation
                _nef_nmr_meta_data.program_version 3.2
                _nef_nmr_meta_data.creation_date   {0}
                _nef_nmr_meta_data.uuid            CCPNprocessXplorNIHCalculation_{1}
                save_
                """.format(dateTimeStr, dateTimeStr)

                fh.write(result.replace('data_default', metaData).replace('                ', ''))

            return

        fileExt = '.sa.viols'
        fileDir = Path.joinpath(self.runPath,'fold' , 'lowestEnergy')
        listOfLowEnergyFiles = [_ for _ in os.listdir(fileDir) if _.endswith(fileExt)]
        getLogger().debug(str(listOfLowEnergyFiles))
        writeViolationsNEF(listOfLowEnergyFiles)

        self.violationDone = True

    def _writeXplorScript(self, scriptPath=None) -> Path:
        """Generate (from template) and write a xplor-script
        :param scriptPath: optional relative path name for script
        :return The absolute path to script as a Path instance
        """

        if scriptPath is not None:
            # optionally define a non-default relative path of the script; i.e. just the filename
            self.scriptPath = scriptPath

        _scriptPath = self.runPath / self.scriptPath
        with _scriptPath.open(mode='w') as fp:
            fp.write(self._getXplorScript())

        _scriptPath.chmod(0o755)

        return _scriptPath

    def _writeTalosScript(self) -> Path:
        """Generate (from template) and write a talos-script
        :return The absolute path to script as a Path instance
        """
        _scriptPath = self.runPath / 'runTalos.sh'
        with _scriptPath.open(mode='w') as fp:
            fp.write(self._getTalosScript())

        _scriptPath.chmod(0o755)

        return _scriptPath

    def _getXplorScript(self):
        """:return The xplor_nih script
        """

        if self.useParallel == True:
            _parallel = f'-smp {self.numberOfCores}'
        else:
            _parallel = ''
        # print(self.parallel, self.parallelNumber, _parallel)
        return f"""#!/bin/sh

# An example of performing a PASD calculation from  NEF-formatted input
#

# This is an executable script for bash, dash or Bourne-shell compatible
# shells. The full procedure can be run using the command
#  sh README
#  
alias xplor='{self._xplorPath}'
alias talosn='{self._talosnPath}'

#    Procedure
#
#  specify the prefix of the input NEF filename (portion without .nef)

  name={self.nefInputPath.stem}

# 
# 1) Generate Talos-N torsion angle restraints from chemical shifts.

  ./runTalos.sh ${{name}}.nef

# This generates ${{name}}_new.nef, which should be used for the 
# the PASD structure calculation.
#

 
#
# 2) a snippet to list spectra in the NEF file:

pyXplor <<EOF
from nefTools import *
nef = readNEF('{{name}}.nef') 
print("%25s %6s" % ("Spectrum Name", "Num Peaks"))
for n in getBlockNames(nef, 'spectrum'):
    print("%25s %6d" %(n, len(getBlock(nef,'spectrum',n).nef_peak.index)))
EOF

#
#  Choose spectrum names to use

  spectra='{self._spectrumNames}'

# 
# 3) Run initMatch3d. The second argument given to the initMatch scripts is the
# name of the spectrum in the NEF file.

for spectrum in $spectra; do xplor initMatch3d.py ${{name}}.nef $spectrum; done

# initMatch3d.py should work for 3D spectra. It does not yet support 2D or
# 4D spectra- making this change is not difficult.

#
# 4) Run jointFilter - generate initial assignment likelihoods based on
# possible assignment connectivities.

xplor jointFilter.py ${{name}}.nef $spectra

# this generates *_pass2.peaks and *_pass2.shiftAssignments

#
# 5) First pass of structure calculation. Initially, assignment likelihoods
# are the jointFilter connectivity-based values. During the structure
# calculation these values are gradually switched over to being based solely
# on structure-based values.

  xplor -parallel {_parallel} pass2.py ${{name}}_new.nef $spectra

# 
# 6) update assignment likelihoods based on the 50 lowest energy structures
# from the previous calculation.

  xplor summarize_pass2.py ${{name}}_new.nef $spectra

# this generates *_pass3.peaks and *_pass3.shiftAssignments


# 
# 7) Second pass of structure calculation

  xplor -parallel {_parallel} pass3.py ${{name}}_new.nef $spectra

# 
# 8) generate final assignment likelihoods based on the 50 lowest energy 
# pass3 structures.

  xplor summarize_pass3.py ${{name}}_new.nef $spectra

# 
# 9) write out a new NEF file using distance restraints from the PASD
# calculation and TalosN dihedral restraints.

  xplor makeNEF.py ${{name}}_new.nef $spectra

# this creates the file out.nef, containing distance restraints from the
# PASD calculation in addition to the Talos-N dihedral restraints.

# 
# 10) run structure calculation using the NEF restraints.

  xplor -parallel {_parallel} fold.py -nef out.nef

# the results from the lowest energy 20 (of 100 total) structures is
# summarized in fold_##.sa.stats

# When run, the script validateFold.sh validates that the number of long-range
# assignments determined by PASD is sufficient, and that the precision of
# the structures calculated by fold.py is an acceptable (small) value.
"""

    def _getTalosScript(self):
        """Get the talos script
        """
        return f"""#!/bin/sh

nefFilename=$1
TALOSN={self._talosnPath}
numProcessors=1 # I found that a value > 1 causes crashes, irreproducibility

if [ ! -f "$1" ]; then
    echo "usage: $0 <file.nef>"
    echo "  creates file_new.nef"
    exit 1
fi

if [ -z "`which $TALOSN 2>/dev/null`" ]; then
    echo "Error: Could not find program named $TALOSN"
    exit 1
fi

#Q: H or HN for amide proteins? - doesn't seem to matter

./genTalosNInput.py $nefFilename

#talos spits messages to stderr - redirect to stdout
$TALOSN -in ${{nefFilename}}.tab -np $numProcessors 2>&1

./talosToNEF.py $nefFilename pred.tab predAll.tab         
"""

XplorNihRunManager.register()
