"""
A class for managing xplor_nih Structure calculation Run's

IN_PROGRESS
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2023"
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
__dateModified__ = "$dateModified: 2023-10-11 09:11:05 +0100 (Wed, October 11, 2023) $"
__version__ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: geertenv $"
__date__ = "$Date: 2020-02-10 10:28:41 +0000 (Thu, February 10, 2022) $"

#=========================================================================================
# Start of code
#=========================================================================================

import os

from distutils.dir_util import copy_tree

from ccpn.util.traits.CcpNmrTraits import \
    Unicode, Dict, List, Bool, CPath, Int, TList
from ccpn.core.lib.CoreTraits import CoreObjectTrait
from ccpn.util.Logging import getLogger
from ccpn.util.Path import aPath, Path

from ccpn.AnalysisStructure.lib.runManagers.RunManagerABC import RunManagerABC
from ccpn.framework.Preferences import getPreferences, \
    XPLOR_NIH_PATH, TALOS_PATH

from ccpn.core.lib.ContextManagers import undoBlockWithoutSideBar, notificationEchoBlocking


class XplorNihRunManager(RunManagerABC):
    """
    Class that maintains xplor_nih structure calculation functionality
    """
    _RUN_TYPE = 'xplor_nih'

    _ENSEMBLE_FILE = 'ensemble.pdb'
    _HIGHEST_ENERGY = 'highestEnergy'
    _LOWEST_ENERGY = 'lowestEnergy'
    _VIOLATIONS_NEF_FILE = 'violations_fold.nef'
    _VIOLATIONS_NEF_FILE_REFINE = 'violations_refine.nef'

    # xplor_nih-specific

    # cleaning up and violation analysis
    nefViolationPath = CPath(default_value=None).tag(
            info='The (relative) path of the violation file in Nef format'
            )

    cleanupDone = Bool(default_value=False).tag(info='flag to indicate if cleanup has been done'
                                                )

    violationDone = Bool(default_value=False).tag(info='flag to indicate if violation analysis has been done'
                                                  )

    ensembleDone = Bool(default_value=False).tag(info='flag to indicate if ensemble has been generated'
                                                 )

    # program-defs; these are not saved to json
    # "redirect" the RunManagerABC definitions
    _EXECUTABLE1 = XPLOR_NIH_PATH
    _xplorPath = RunManagerABC._executable1  # just a better name

    _EXECUTABLE2 = TALOS_PATH
    _talosnPath = RunManagerABC._executable2  # just a better name

    peakLists = TList(CoreObjectTrait('PeakList'), default_value=[]).tag(
            info='The list of peakList objects used in the structure calculation run'
            )
    chain = TList(CoreObjectTrait('Chain'), default_value=[]).tag(
            info='The list of chain object used in the structure calculation run'
            )

    chemicalShiftList = TList(CoreObjectTrait('ChemicalShiftList'), default_value=[]).tag(
            info='The list of chemicalShiftList object used in the '
                 'structure calculation run'
            )

    restraintList = V3ObjectList(default_value=[]).tag(
            info='The list of restraintList object used in the '
                 'structure calculation run'
            )
    dihedralRestraints = V3ObjectList(default_value=[]).tag(
                                    info='The list of dihedral restraint object used in the '
                                         'structure calculation run'
    )
    def __init__(self, project, **kwds):
        """
        :param project: the project instance
        """
        super().__init__(project=project, **kwds)

        self.doRefine = False
        self.refinePath = ""
        self.refineAll = False
        self.refineStructures = 100
        self.returnFraction = 0.2
        self.refinementSteps = 50
        self.appendRefine = False
        self.processFold = False
        self.processRefine = False
        self._xplorVersion = None
        self._xplorPath = None
        self.useMulticore = False

        self.nefInputPath = 'input.nef'

        # default path and version to the one set in the preferences.
        _preferences = getPreferences()

        if len(_preferences.get(XPLOR_NIH_PATH)) is not None:

            self.set_xplorPath(_preferences.get(XPLOR_NIH_PATH))


    def set_xplorPath(self, newPath, version=None):

        """
        Set the _xplorPath and update _xplorVersion.
        """
        self._xplorPath = newPath

        if version == None or version == 0:
            self.get_xplorVersion()
        else:
            self._xplorVersion = float(version)
        #print(f"New xplorPath set: {self._xplorPath}")

    def get_xplorVersion(self):
        # Update version based on the new path
        if self._xplorPath is not None:
            if "3.5" in str(self._xplorPath):  #test
                self._xplorVersion = 3.5
            elif "3.6" in str(self._xplorPath):
                self._xplorVersion = 3.5
            elif "3.7" in str(self._xplorPath):
                self._xplorVersion = 3.5
            elif "3.8" in str(self._xplorPath):
                self._xplorVersion = 3.8
            elif "3.9" in str(self._xplorPath):
                self._xplorVersion = 3.8
            else:
                self._xplorVersion = None  # Default if no version match
        else:
            self._xplorVersion = None

    @property
    def _xplorRootDirectory(self):
        """:return the xplor root directory; or None if self._xplorPath is undefined
        """

        # change so that this points to the local xplor NIH resource folder.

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
            return self._xplorRootDirectory / 'eginput' / 'pasd' / 'nef'

    @property
    def _xplorBinDirectory(self):
        """:return the xplor bin directory; or None if self._xplorPath is undefined
        """
        if self._xplorPath is None:
            return None
        else:
            return self._xplorRootDirectory / 'bin'

    @property
    def _ens2pdb(self):
        """:return the end2pdb script; or None if self._xplorPath is undefined
        """
        if self._xplorPath is None:
            return None
        else:
            return self._xplorBinDirectory / 'ens2pdb'

    @property
    def _getBest(self):
        """:return the getBest script; or None if self._xplorPath is undefined
        """
        if self._xplorPath is None:
            return None
        else:
            return self._xplorBinDirectory / 'getBest'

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
        _spectrumNames = [pl.spectrum.name + '`' + str(pl.serial) + '`' for pl in self.peakLists]
        # convert to a single string of names
        # print(_spectrumNames)
        return ' '.join(_spectrumNames)

    @property
    def _foldDirectory(self) -> Path:
        """:return the absolute path to the 'fold' directory as a Path instance"""
        return self.runPath / 'fold'

    @property
    def _refineDirectory(self) -> Path:
        """:return the absolute path to the 'refine' directory as a Path instance"""
        return self.runPath / 'refine'

    def restoreState(self, runPath=None):
        """Restore the settings from json-file in directory runPath
        (defaults to the directory defined by current settings).

        :param runPath: the path to the directory
        """
        super().restoreState(runPath=runPath)
        # patch to check if calculation was done; look for 'fold' files (or directory)
        self.calculationDone = self.calculationDone or (len(list(self.runPath.glob('fold*'))) > 0)
        self.processDone = self.processDone or (self.cleanupDone and self.ensembleDone)

    #-------------------------------------------------------------------------------
    def getStateJson(self):
        if os.path.exists(self.stateJsonPath):
            loaded_data = self.load_from_json(self.stateJsonPath)

            try:
                self.pathData.set(loaded_data['pathToMMCif'])
            except:
                print('No previous data')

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
        _runPath = self.fetchDirectory()
        print(_runPath)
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

        # step 3: write xplor_nih scipt
        if self.doRefine:
            _refineScript = self._writeRefineScript()
            logger.debug('Created script "%s"' % _refineScript)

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
        """Cleans up the xplor_nih files; puts in more structured directories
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

        refine_ = self.runPath.fetchDir('refine')
        for path in self.runPath.glob('refine_*'):
            newPath = refine_ / path.name
            path.rename(newPath)

        xplor_log_ = self.runPath.fetchDir('xplor_log')
        for path in self.runPath.glob('xplor.log*'):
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
        for path in self.runPath.glob('*.peaks*'):
            newPath = peaks_ / path.name
            path.rename(newPath)
        for path in self.runPath.glob('*Assignments*'):
            newPath = peaks_ / path.name
            path.rename(newPath)
        for path in self.runPath.glob('*exceptions*'):
            newPath = peaks_ / path.name
            path.rename(newPath)
        for path in self.runPath.glob('*.pasd'):
            newPath = peaks_ / path.name
            path.rename(newPath)

        self.cleanupDone = True

    def _processStatsFile(self, statsFile=None) -> list:
        """
        :return a list of filenames for the lowest energy structures
        """
        # process the 'fold_##.sa.stats' file
        # statsFile = self._foldDirectory / 'fold_##.sa.stats'
        filenames = []
        foundStart = False

        with open(statsFile) as f:
            for line in f.readlines():
                if "energy       RMSD       RMSD" in line:
                    foundStart = True
                    continue

                if foundStart:
                    lineToRecord = line.split()
                    if len(lineToRecord) != 4:
                        break
                    filenames.append(lineToRecord[0])
        return filenames

    def _makeEnsembleFromPdbFiles(self, pdbFiles: list, dir=None) -> Path:
        """Use the xplor_nih script to assemble the pdbFiles into an ensemble
        :param pdbFiles: a list of pdbFiles
        :return the ensemble as a Path instance
        """
        cwd = os.getcwd()
        os.chdir(dir)
        # print(os.getcwd())

        pdbFilesNames = ' '.join([str(elem) for elem in pdbFiles])
        command = f'{self._ens2pdb} {pdbFilesNames}  > {self._ENSEMBLE_FILE}'
        # print(command)
        os.system(command)

        os.chdir(cwd)
        return self._foldDirectory / self._ENSEMBLE_FILE

    def _makeEnsemble(self):
        """Make an ensemble of the output files
        """

        if not self.cleanupDone:
            raise RuntimeError('Trying to make ensemble before cleanup')

        if self.processFold:
            # obtain a list of filenames of the (20) lowest energy structures
            dir = self._foldDirectory
            filenames = self._processStatsFile(statsFile=dir / 'fold_##.sa.stats')

            # create the ensemble file
            ensemblePath = self._makeEnsembleFromPdbFiles(filenames, dir=dir)
            getLogger().debug(f'Created {ensemblePath}')

            # copy the lowest energy structure
            lowest = dir / filenames[0] + '.cif'
            lowest2 = dir / 'lowestEnergyStructure.cif'
            lowest.copyFile(lowest2, overwrite=True)

            # check / make subdirectories on foldDirectory to sort the ensemble members
            highEnergyDir = dir.fetchDir(self._HIGHEST_ENERGY)
            lowEnergyDir = dir.fetchDir(self._LOWEST_ENERGY)

            for path in dir.glob('fold_*.sa'):
                if path.name in filenames:
                    # This is a low-energy structure
                    _dir = lowEnergyDir
                else:
                    _dir = highEnergyDir

                # move the files
                for _suffix in ('', '.cif', '.viols'):
                    _p = path + _suffix
                    newPath = _dir / _p.name
                    _p.rename(newPath)

            self.ensembleDone = True

        if self.processRefine:
            # obtain a list of filenames of the (20) lowest energy structures
            dir = self._refineDirectory
            filenames = self._processStatsFile(statsFile=dir / 'refine_##.sa.stats')

            # create the ensemble file
            ensemblePath = self._makeEnsembleFromPdbFiles(filenames, dir=dir)
            getLogger().debug(f'Created {ensemblePath}')

            # copy the lowest energy structure
            lowest = dir / filenames[0] + '.cif'
            lowest2 = dir / 'lowestEnergyStructure.cif'
            lowest.copyFile(lowest2, overwrite=True)

            # check / make subdirectories on foldDirectory to sort the ensemble members
            highEnergyDir = dir.fetchDir(self._HIGHEST_ENERGY)
            lowEnergyDir = dir.fetchDir(self._LOWEST_ENERGY)

            for path in dir.glob('refine_*.sa'):
                if path.name in filenames:
                    # This is a low-energy structure
                    _dir = lowEnergyDir
                else:
                    _dir = highEnergyDir

                # move the files
                for _suffix in ('', '.cif', '.viols'):
                    _p = path + _suffix
                    newPath = _dir / _p.name
                    _p.rename(newPath)

            self.ensembleDone = True

        if self.processRefine:
            # obtain a list of filenames of the (20) lowest energy structures
            dir = self._refineDirectory
            filenames = self._processStatsFile(statsFile=dir / 'refine_##.sa.stats')

            # create the ensemble file
            ensemblePath = self._makeEnsembleFromPdbFiles(filenames, dir=dir)
            getLogger().debug(f'Created {ensemblePath}')

            # copy the lowest energy structure
            lowest = dir / filenames[0] + '.cif'
            lowest2 = dir / 'lowestEnergyStructure.cif'
            # lowest.copyFile(lowest2, overwrite=True)

            # check / make subdirectories on foldDirectory to sort the ensemble members
            highEnergyDir = dir.fetchDir(self._HIGHEST_ENERGY)
            lowEnergyDir = dir.fetchDir(self._LOWEST_ENERGY)

            for path in dir.glob('refine_*.sa'):
                if path.name in filenames:
                    # This is a low-energy structure
                    _dir = lowEnergyDir
                else:
                    _dir = highEnergyDir

                # move the files
                for _suffix in ('', '.cif', '.viols'):
                    _p = path + _suffix
                    newPath = _dir / _p.name
                    _p.rename(newPath)

            self.ensembleDone = True

    def _runViolationAnalysis(self):
        """Run Garys violation analysis routines
        """
        from ccpn.AnalysisStructure.lib.runManagers.analyseXplorViolations import analyseXplorViolations

        analyseXplorViolations(path=self._foldDirectory / self._LOWEST_ENERGY,
                               nefPath=self.runPath / self._VIOLATIONS_NEF_FILE,
                               statsGlob='fold_*.sa.viols', matcher='fold_([0-9]+).sa.viols')
        self.violationDone = True

    def _runViolationAnalysisRefine(self):
        """Run Garys violation analysis routines
        """
        from ccpn.AnalysisStructure.lib.runManagers.analyseXplorViolations import analyseXplorViolations

        analyseXplorViolations(path=self._refineDirectory / self._LOWEST_ENERGY,
                               nefPath=self.runPath / self._VIOLATIONS_NEF_FILE_REFINE,
                               statsGlob='refine_*.sa.viols', matcher='refine_([0-9]+).sa.viols'
                               )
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

    def _writeRefineScript(self) -> Path:
        """Generate (from template) and write a refine-script
        :return The absolute path to script as a Path instance
        """
        _scriptPath = self.runPath / 'refine.py'
        with _scriptPath.open(mode='w') as fp:
            fp.write(self._getRefineScript())

        _scriptPath.chmod(0o755)

        return _scriptPath

    def _getXplorScript(self):
        """:return The xplor_nih script
        """

        if self.useMulticore == True:
            _multicore = f'-smp {self.numberOfCores}'
        else:
            _multicore = ''
        # print(self.parallel, self.parallelNumber, _multicore)

        script = ""
        #print("XPLOR_NIH_PATH:", XPLOR_NIH_PATH, type(XPLOR_NIH_PATH))
        if self._xplorVersion == 3.5:  #"3.5" in XPLOR_NIH_PATH:
            print('xplor 3.5, 3.6, 3.7')
            script = f"""#!/bin/sh

# An example of performing a PASD calculation from  NEF-formatted input
# This setup is compatible with xplor-nih version 3.5, 3.7,  3.7.0.1
# It is not compatible with version 3.6

# This is an executable script for bash, dash or Bourne-shell compatible
# shells. The full procedure can be run using the command
#  ./script.sh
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
nef = readNEF('${{name}}.nef') 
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

  xplor -parallel {_multicore} pass2.py ${{name}}_new.nef $spectra

# 
# 6) update assignment likelihoods based on the 50 lowest energy structures
# from the previous calculation.

  xplor summarize_pass2.py ${{name}}_new.nef $spectra

# this generates *_pass3.peaks and *_pass3.shiftAssignments


# 
# 7) Second pass of structure calculation

  xplor -parallel {_multicore} pass3.py ${{name}}_new.nef $spectra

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

  xplor -parallel {_multicore} fold.py -nef out.nef

# the results from the lowest energy 20 (of 100 total) structures is
# summarized in fold_##.sa.stats

# 
# 11) run a refinement of the lowest energy structures from the fold
#     calculation. Ten structures will be calculated for each input
#     structure.

  xplor -parallel {_multicore} refine.py -nef out.nef \
                 $(getBest -num 10 -suffix .cif fold_##.sa.stats)

# When run, the script validateFold.sh validates that the number of long-range
# assignments determined by PASD is sufficient, and that the precision of
# the structures calculated by fold.py is an acceptable (small) value.

"""


            if self.appendRefine:
                script = script + """# Optional refine
    
    lowestEnergy="$(grep -o 'fold_\w*.sa' fold_\#\#.sa.stats   | head -1)"
    xplor refine.py -nef out.nef -cif $lowestEnergy 
     
     """

        if self._xplorVersion == 3.8:  #"3.8" in XPLOR_NIH_PATH:
            print('xplor 3.8')
            script = f"""#!/bin/sh

alias talosn='{self._talosnPath}'
alias xplor='{self._xplorPath}'
alias ens2pdb='{self._ens2pdb}'
alias getBest='{self._getBest}'

# An example of performing a PASD calculation from  NEF-formatted input
# This setup is compatible with xplor-nih version 3.8

# This is an executable script for bash, dash or Bourne-shell compatible
# shells. The full procedure can be run using the command
#  ./script.sh
 

#    Procedure
# 
#  Root of the input NEF filename (portion without .nef)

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
nef=readNEF('${{name}}_new.nef') 
print(f"{{'Spectrum Name':<50}} Num Peaks")
for n in getBlockNames(nef,'spectrum'):
    n=n[17:]
    print(f"{{n:<50}} {{len(getBlock(nef,'spectrum',n).nef_peak.index):6}}")
print(f"{{'Distance Table Name':<50}} Num Restraints")
for n in getBlockNames(nef,'distance'):
    n=n[28:]
    print(f"{{n:<50}} ",end='')
    print(f"{{len(getBlock(nef,'distance',n).nef_distance_restraint.index):6}}")
EOF

#
#  Choose spectrum names to use

  spectra='{self._spectrumNames}'

# optional distance restraint names
  distRestraints=""

#likelihood cutoff. Peak assignments with likelihoods lower than this value
# will be de-activated.
  likelihoodCutoff="-likelihoodCut 0.4"

# 
# 3) Run initMatch3d. The second argument given to the initMatch scripts is the
# name of the spectrum in the NEF file. It should work for 3D, 2D and 4D.

for spectrum in $spectra; do xplor initMatch.py ${{name}}_new.nef $spectrum; done

#
# 4) Run jointFilter - generate initial assignment likelihoods based on
# possible assignment connectivities. In connectivities implied by distance
# restraints if distRestraints is specified.

xplor jointFilter.py ${{name}}_new.nef *pass1.pasd

# this generates *_pass2.pasd files

#
# 5) First pass of structure calculation. Initially, assignment likelihoods
# are the jointFilter connectivity-based values. During the structure
# calculation these values are gradually switched over to being based solely
# on structure-based values. Additionally, explicit distance restraints can
# be passed using the distRestraints variable.

xplor -parallel {_multicore} pass2.py $distRestraints ${{name}}_new.nef *pass2.pasd \\
      $likelihoodCutoff

# After the structures are calculated, pass2.py generates *_pass3.pasd
# files used for pass3. These can be calculated separately using
#
#   xplor analyzeStructurePass.py -inPassName pass2 -outPassName pass3 \
#             ${{name}}_new.nef *pass2.pasd
# 
# This step updates assignment likelihoods based on the 50 lowest
# energy structures from the structure calculation. 

# 
# 6) Second pass of structure calculation

xplor -parallel {_multicore} pass3.py $distRestraints ${{name}}_new.nef *pass3.pasd \\
      $likelihoodCutoff

# After the structures are calculated, pass3.py generates *_final.pasd
# files. These could also be calculated separately using
#
#   xplor analyzeStructurePass.py -inPassName pass3 -outPassName final
# 
# This step generates assignment likelihoods based on the 50 lowest
# energy structures from the pass3 structure calculation.

#
# At any stage in the calculation a contact map can be made using
#  pasdContactMap.py:
#
#  ./pasdContactMap.py -plot -nef CCPN_H1GI_clean.nef \
#        -refFilename 1uhm.pdb *pass3.pasd
#

# 
# 7) write out a new NEF file using distance restraints from the PASD
# calculation and TalosN dihedral restraints.


xplor makeNEF.py ${{name}}_new.nef *final.pasd \\
      $likelihoodCutoff


# this creates the file out.nef, containing distance restraints from the
# PASD calculation in addition to the Talos-N dihedral restraints.

# 
# 8) run structure calculation using the NEF restraints and, optionally,
#    the name of saveframes containing distance restraints. If the
#    $distRestraints argument is omitted, then all distance restraints in
#    out.nef are used in the calculation.

#distRestraintNames='`20`hBond:'

distRestraintNames="${{distRestraintNames}}$(echo $spectra | sed 's/ /:/g')"

xplor -parallel {_multicore} fold.py -nef out.nef -dist $distRestraintNames

# the results from the lowest energy 20 (of 100 total) structures is
# summarized in fold_##.sa.stats

ens2pdb $(getBest fold_##.sa.stats) > ensemble_fold.pdb

# 
# 9) run a refinement of the lowest energy structures from the fold
#    calculation. Ten structures will be calculated for each input
#    structure. Again, if the $distRestraints argument is omitted, then all
#    distance restraints in out.nef are used in the calculation.

xplor -parallel {_multicore} refine.py -nef out.nef -dist $distRestraintNames \\
      $(getBest -num 10 -suffix .cif fold_##.sa.stats)

# When run, the script validateCalc.sh validates that the number of long-range
# assignments determined by PASD is sufficient, and that the precision of
# the structures calculated by fold.py is an acceptable (small) value.
  
ens2pdb $(getBest -num 10 refine_##.sa.stats) > ensemble_refine.pdb

"""

        return script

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

    def _getRefineScript(self):
        """Get the refine script
        """
        file = open(self.refinePath, 'r')
        f = file.read()
        file.close()

        if self.refineAll == False:
            f = f.replace('{{structureNums}}', '[]')
            f = f.replace('{{numStructures}}', str(self.refineStructures))
            f = f.replace('{{fraction}}', str(self.returnFraction))
            f = f.replace('{{averageRefineSteps}}', str(self.refinementSteps))
        if self.refineAll == True:
            f = f.replace('{{structureNums}}', '[]')
            f = f.replace('{{numStructures}}', '-1')
            f = f.replace('{{fraction}}', '1')
            f = f.replace('{{averageRefineSteps}}', str(self.refinementSteps))

        return f

    def writeNefInputFile(self, _nefPath=None, _pidList=None) -> Path:
        """Generate the input in Nef format
        :return The absolute path to the Nef input file as a Path instance
        """

        if _pidList is None:
            _pidList = []

            if len(self.chemicalShiftList) == 0:
                raise RuntimeError('Undefined chemicalShiftList')
            for csl in self.chemicalShiftList:
                _pidList.append(csl.pid)

            if len(self.chain) == 0:
                raise RuntimeError('Undefined chain(s); need at least one')
            for chn in self.chain:
                _pidList.append(chn.pid)

            if len(self.peakLists) == 0:
                raise RuntimeError('Undefined peakList(s); need at least one')
            for pl in self.peakLists:
                _pidList.append(pl.pid)

            for rl in self.restraintList:
                _pidList.append(rl.pid)

            if len(self.dihedralRestraints) > 0:
                for rl in self.dihedralRestraints:
                    _pidList.append(rl.pid)
                # if dihedrals are already provided then talos not needed so need talos output nef (which ends _new)
                self.nefInputPath = 'input_new.nef'

        if _nefPath == None:
            _nefPath = self.runPath / self.nefInputPath
        else:
            _nefPath = self.runPath / _nefPath

        self.project.exportNef(path=_nefPath,
                               overwriteExisting=True, skipPrefixes=['ccpn'],
                               expandSelection=False, includeOrphans=True,
                               pidList=_pidList)
        return _nefPath


XplorNihRunManager.register()
