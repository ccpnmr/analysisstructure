"""
A class for managing xplor_nih Structure calculation Run's

IN_PROGRESS
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2025"
__credits__ = ("Ed Brooksbank, Morgan Hayward, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Daniel Thompson",
               "Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license",
               )
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y"
                 )
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: eliza $"
__dateModified__ = "$dateModified: 2025-02-11 14:29:08 +0000 (Tue, February 11, 2025) $"
__version__ = "$Revision: 3.3.1 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: geertenv $"
__date__ = "$Date: 2020-02-10 10:28:41 +0000 (Thu, February 10, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================

import os

from ccpn.util.traits.CcpNmrTraits import \
    Unicode, Dict, List, V3ObjectList, V3Object, Bool, CPath, Int
from ccpn.util.Logging import getLogger
from ccpn.util.Path import aPath, Path

from ccpn.AnalysisStructure.lib.runManagers.RunManagerABC import RunManagerABC

class AriaRunManager(RunManagerABC):
    """
    Class that maintains xplor_nih structure calculation functionality
    """
    _RUN_TYPE = 'Aria'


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

    # program-defs; these are not saved to json

    peakLists = V3ObjectList(default_value=[]).tag(
                                    info='The list of peakList objects used in the structure calculation run'
    )
    chain = V3ObjectList(default_value=[]).tag(
                                    info='The list of chain object used in the structure calculation run'
    )

    chemicalShiftList = V3ObjectList(default_value=[]).tag(
                                    info='The list of chemicalShiftList object used in the structure calculation run'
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

        # Create a new directory with a time stamp
        _runPath = self.fetchDirectory()

        # step 1; create the Nef input file
        _nefInputPath = self.writeNefInputFile()

        self.setupDone = True

        return _runPath

    def processCalculation(self):
        """Process the resulting Xplor-generated files;
        includes cleanup, violation analysis and ensemble generation
        """

        return

    #-------------------------------------------------------------------------------
    # Helper code
    #-------------------------------------------------------------------------------

    def writeNefInputFile(self, _nefPath = None, _pidList = None) -> Path:
        """Generate the input in Nef format
        :return The absolute path to the Nef input file as a Path instance
        """

        if _pidList is None:
            _pidList = []

            if len(self.chemicalShiftList) == 0:
                raise RuntimeError('Undefined chemicalShiftList')
            for csl in self.chemicalShiftList:
                _pidList.append(csl.pid)

            if len(self.chain) == 0 :
                raise RuntimeError('Undefined chain(s); need at least one')
            for chn in self.chain:
                _pidList.append(chn.pid)

            if len(self.peakLists) == 0:
                raise RuntimeError('Undefined peakList(s); need at least one')
            for pl in self.peakLists:
                _pidList.append(pl.pid)

            #if len(self.peakLists) == 0:
            #    raise RuntimeError('Undefined peakList(s); need at least one')
            for rl in self.restraintList:
                _pidList.append(rl.pid)


        if _nefPath == None:
            _nefPath = self.runPath / self.nefInputPath
        else:
            _nefPath = self.runPath / _nefPath

        self.project.exportNef(path=_nefPath,
                               overwriteExisting=True, skipPrefixes=['ccpn'],
                               expandSelection=False, includeOrphans=True,
                               pidList=_pidList)
        return _nefPath

AriaRunManager.register()
