"""
AnalysisStructure Gui
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2024"
__credits__ = ("Ed Brooksbank, Morgan Hayward, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Daniel Thompson",
               "Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2024-09-11 15:57:17 +0100 (Wed, September 11, 2024) $"
__version__ = "$Revision: 3.2.5 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: gvuister $"
__date__ = "$Date: 2024-02-09 10:28:40 +0000 (Fri, Feb 09, 2024) $"
#=========================================================================================
# Start of code
#=========================================================================================

from ccpn.AnalysisAssign.gui.Gui import AnalysisAssignGui
from ccpn.ui.gui.menus.MenuDefs import MACRO_MENU
from ccpn.ui.gui.menus._MenuItems import Menu, Action, Separator

from ccpn.util.decorators import logCommand


class AnalysisStructureGui(AnalysisAssignGui):
    """Extended Gui interface for AnalysisStructure
    """

    def _getMenuDefs(self):
        """:return the MenuDefs instance; modified with AnalysisStructure menu additions
        """
        menuDefs = super()._getMenuDefs()

        menuDef = \
    Menu('Structure',
        # ("Load PDB", self.loadPDB, [('shortcut', 'lp')]),
        # ("Load NEF", self.loadNEF, [('shortcut', 'ln')]),

        Action("Match to Molecule", self._matchToMoleculeCallback, shortcut='mo', enabled=False),
        Action("Chain(s) from Structure", self._chainsFromStructureCallback, shortcut='cs', enabled=False),

        Separator(),
        Action("Find Consensus...", self._findConsensusCallback, shortcut='fc', enabled=False),
        Action("Superpose", self._superposeCallback, shortcut='su', enabled=False),

        Separator(),
        Action("Restraint Analysis Inspector", self._showRestraintAnalysisInspectorCallback, shortcut='at'),
        Action("Validate Restraints", self._validateRestraintsCallback, shortcut='vr', enabled=False),

        Separator(),
        Action("Restricted Peak Pick", self._restrictedPeakPickCallback, enabled=True),
        Action("Remove Diagonal Peaks", self._removeDiagonalPeaksCallback, enabled=True),

        Separator(),
        Action("Set up XPLOR_NIH Structure Calculation", self._setupXPLORCalculationCallback, enabled=True),
        Action("Process XPLOR_NIH Calculation Results", self._processXPLORCalculationCallback, enabled=True),
        Action("Split Accepted and Rejected Peaks", self._splitAcceptedRejectedPeaksCallback, enabled=True),

        Separator(),
        Action("Create Restraint Analysis Results", self._createRestraintAnalysisResultsCallback, enabled=True),
        Action("Submit to wwPDB", self._submitToWWPDBCallback, shortcut='sw', enabled=False),
        Action("Import wwPDB Validation Report", self._importWWPDBValidationCallback, enabled=True),

    )  # end Menu Structure

        # put it before the MACRO_MENU
        menuDefs.insertBefore([MACRO_MENU], menuDef=menuDef)

        return menuDefs

    def _showRestraintAnalysisInspectorCallback(self):
        """Callback for showing the RestrainAnalysis inspector
        """
        self.showRestraintAnalysisInspector()

    @logCommand('ui.')
    def showRestraintAnalysisInspector(self, position: str = 'bottom', relativeTo=None, peakList=None):
        """Show the RestraintAnalysis Inspector.
        :param position: relative position where to place the module (e.g. 'top', bottom', 'left', 'right')
        :param relativeTo: module relative to which position is applied.
        :param peakList: optional PeakList to populate the module
        """
        from ccpn.ui.gui.modules.RestraintAnalysisTable import RestraintAnalysisTableModule
        _module = self._showModule(RestraintAnalysisTableModule, position=position, relativeTo=relativeTo)
        if peakList:
            _module.selectPeakList(peakList)
        return _module

    def _restrictedPeakPickCallback(self):
        from ccpn.ui.gui.widgets.MessageDialog import showWarning
        from ccpn.AnalysisStructure.gui.popups.RestrictedPeakPickPopup import RestrictedPeakPickPopup

        if len(self.current.peaks) == 0:
            showWarning('No current peaks', 'Select peak(s) to start Restricted Peak Pick on a target spectrum.')
            return
        popup = RestrictedPeakPickPopup(mainWindow=self.mainWindow)
        popup.show()
        popup.raise_()

    def _removeDiagonalPeaksCallback(self):
        from ccpn.AnalysisStructure.gui.popups.DeleteDiagonalPeaksPopup import DeleteDiagonalPeaksPopup

        popup = DeleteDiagonalPeaksPopup(mainWindow=self.mainWindow)
        popup.show()
        popup.raise_()

    def _setupXPLORCalculationCallback(self):
        from ccpn.AnalysisStructure.gui.SetupXplorStructureCalcPopup import SetupXplorStructureCalculationPopup
        popup = SetupXplorStructureCalculationPopup(parent=self.mainWindow, mainWindow=self.mainWindow)
        popup.exec()

    def _processXPLORCalculationCallback(self):
        from ccpn.AnalysisStructure.gui.ProcessXplorStructureCalculationPopup import ProcessXplorCalculationFolderPopup
        popup = ProcessXplorCalculationFolderPopup(parent=self.mainWindow, mainWindow=self.mainWindow)
        popup.exec()

    def _splitAcceptedRejectedPeaksCallback(self):
        from ccpn.AnalysisStructure.gui.SplitAcceptedRejectedPeaksPopup import SplitAcceptedRejectedPeaksPopup
        popup = SplitAcceptedRejectedPeaksPopup(parent=self.mainWindow, mainWindow=self.mainWindow)
        popup.exec()

    def _createRestraintAnalysisResultsCallback(self):  # , position='top', relativeTo=None):
        """Display the Create Restraint Analysis Results Plugin
        """
        from ccpn.AnalysisStructure.gui.popups.RestraintAnalysisPopup import RestraintAnalysisPopup
        popup = RestraintAnalysisPopup(parent=self.mainWindow, mainWindow=self.mainWindow)
        popup.exec_()

    def _importWWPDBValidationCallback(self):
        from ccpn.AnalysisStructure.gui.importWWPDBdataPopup import ImportWWPDBdataPopup
        popup = ImportWWPDBdataPopup(parent=self.mainWindow, mainWindow=self.mainWindow)
        popup.exec()


    def _matchToMoleculeCallback(self):
        pass

    def _chainsFromStructureCallback(self):
        pass

    def _findConsensusCallback(self):
        pass

    def _superposeCallback(self):
        pass

    def _validateRestraintsCallback(self):
        pass

    def _submitToWWPDBCallback(self):
        pass
