"""
A class vor managing Structure calculation Run's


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
__dateModified__ = "$dateModified: 2022-02-11 11:45:57 +0000 (Fri, February 11, 2022) $"
__version__ = "$Revision: 3.1.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: geertenv $"
__date__ = "$Date: 2020-02-10 10:28:41 +0000 (Thu, February 10, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================

import sys
import pkgutil
import inspect

from ccpn.util.traits.CcpNmrJson import Constants, update, CcpNmrJson
from ccpn.util.traits.CcpNmrTraits import \
    Unicode, Dict, List, V3ObjectList, V3Object, Bool, Path, Int
from ccpn.util.Logging import getLogger
from ccpn.util.Path import aPath


class RunManager(CcpNmrJson):
    """
    Class that maintains structure calculation and save/restore functionality
    """
    _RUN_TYPE = 'xplor_nih'

    classVersion = 3.1
    saveAllTraitsToJson = True

    WARNING = Unicode('This is a runManager file; it will be automatically overwritten')

    runType = Unicode(default_value=_RUN_TYPE).tag(
                     info='The type of structure calculation run')
    runName = Unicode(allow_none=True, default_value=None).tag(
                      info='The name of the structure calculation run')
    runId = Int(allow_none=False, default_value=1).tag(
                      info='The id of the structure calculation run')

    # data-related attributes
    peakLists = V3ObjectList(default_value=[]).tag(
                             info='The list of peakList objects used in the structure calculation run')
    chain = V3Object().tag(info='The chain object used in the structure calculation run'
                           )
    nefRestraintFile = Path(allow_none=True, default_value=None).tag(
                            info='The (relative) path of the restraints file in Nef format, used in the structure calculation run')
    nefViolationFile = Path(allow_none=True, default_value=None).tag(
                            info='The (relative) path of the violation file in Nef format')
    cleanupDone = Bool().tag(info='flag to indicate if cleanup has been done'
                             )

    def __init__(self, project):
        super().__init__()
        self._project = project

    @property
    def project(self):
        """:return the Project instance"""

    @property
    def path(self):
        """Path of layout json file in the current project"""
        return self.application.dataPath

    def saveState(self, path=None):
        """Save the state of self to json-file
        """
        if path is None:
            path = self.path

        path = aPath(path).assureSuffix('.json')
        self.save(path.asString())

    def restoreState(self, path=None):
        """Restore the settings from json-file path
        """
        if path is None:
            path = self.path
        path = aPath(path)
        self.restore(path.asString())  # This restores the data from path

    def __str__(self):
        return '<%s: %s, %s>' % (self.__class__.__name__, self.runType, self.path)

