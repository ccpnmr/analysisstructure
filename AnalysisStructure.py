"""
AnalysisAssign Program
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2021-01-21 17:37:14 +0000 (Thu, January 21, 2021) $"
__version__ = "$Revision: 3.0.3 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: CCPN $"
__date__ = "$Date: 2017-04-07 10:28:40 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================


from ccpn.AnalysisAssign.AnalysisAssign import Assign
from ccpn.ui.gui.widgets.FileDialog import DataFileDialog


class Structure(Assign):
    """Root class for Structure application
    """

    def __init__(self, applicationName, applicationVersion, commandLineArguments):
        Assign.__init__(self, applicationName, applicationVersion, commandLineArguments)

    def setupMenus(self):
        super(Structure, self).setupMenus()
        menuSpec = ('Structure', [
            # ("Load PDB", self.loadPDB, [('shortcut', 'lp')]),
            # ("Load NEF", self.loadNEF, [('shortcut', 'ln')]),

            ("Run Structure Calculation", self.showRunStructureCalculationPopup, [('shortcut', 'rs')]),
            (),
            ("Match to Molecule", self.matchToMolecule, [('shortcut', 'mo'), ('enabled', False)]),
            ("Chain(s) from Structure", self.chainsFromStructure, [('shortcut', 'cs'), ('enabled', False)]),
            (),
            ("Find Consensus...", self.findConsensus, [('shortcut', 'fc'), ('enabled', False)]),
            ("Superpose", self.superpose, [('shortcut', 'su'), ('enabled', False)]),
            (),
            ("Validate Restraints", self.validateRestraints, [('shortcut', 'vr'), ('enabled', False)]),
            (),
            ("Submit to wwPDB", self.submitToWWPDB, [('shortcut', 'sw'), ('enabled', False)]),
            ])
        self.addApplicationMenuSpec(menuSpec, position=4)

    def loadData(self, paths=None, text=None, filter=None):
        if paths is None:
            dialog = DataFileDialog(parent=self.ui.mainWindow, acceptMode='load',
                                    fileFilter=filter)
            dialog._show()
            path = dialog.selectedFile()
            if not path:
                return
            paths = [path]

        elif isinstance(paths, str):
            paths = [paths]

        for path in paths:
            self.project.loadData(path)

    def loadPDB(self):
        self.loadData(text='Load PDB File', filter='*.pdb')

    def loadNEF(self):
        self.loadData(text='Load NEF File', filter='*.nef')

    def showRunStructureCalculationPopup(self):
        from ccpn.AnalysisStructure.gui.RunStructureCalcPopup import RunStructureCalculationPopup
        popup = RunStructureCalculationPopup(mainWindow=self.ui.mainWindow)
        popup.show()
        popup.raise_()

    def matchToMolecule(self):
        pass

    def chainsFromStructure(self):
        pass

    def findConsensus(self):
        pass

    def superpose(self):
        pass

    def validateRestraints(self):
        pass

    def submitToWWPDB(self):
        pass
