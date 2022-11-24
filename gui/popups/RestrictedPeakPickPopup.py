"""
This functionality removes the diagonal (i.e. the H,H) peaks of a 3D-NOESY spectrum
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2022"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2022-11-24 19:03:30 +0000 (Thu, November 24, 2022) $"
__version__ = "$Revision: 3.1.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: CCPN $"
__date__ = "$Date: 2022-02-02 14:08:56 +0000 (Wed, February 02, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================

import math
from ccpn.core.lib.ContextManagers import undoBlock, notificationBlanking, undoBlockWithoutSideBar
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox, ScientificDoubleSpinBox
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.popups.Dialog import CcpnDialog
from ccpn.ui.gui.widgets.MessageDialog import showWarning
import ccpn.ui.gui.widgets.CompoundWidgets as cw
from ccpn.ui.gui.widgets.PulldownListsForObjects import SpectrumPulldown, PeakListPulldown



PriorityExpTypeSpectra = ['H[C]_H.through-space']  # show first on the list spectra with this ExpType


class RestrictedPeakPickPopup(CcpnDialog):

    def __init__(self, parent=None, mainWindow=None, title='Restricted PeakPick', **kw):
        CcpnDialog.__init__(self, parent, setLayout=True, windowTitle=title, **kw)
        self.mainWindow = mainWindow
        self.application = mainWindow.application
        self.project = mainWindow.application.project
        self.current = mainWindow.application.current
        self._createWidget()
        if len(self.current.peaks)==0:
            showWarning('No current peaks', 'Select peak(s) to start Restricted Peak Pick on a target spectrum.')

    def _createWidget(self):
        n = 0
        self.peakListPullDownCW = PeakListPulldown(self, labelText='Target PeakList',
                                                   filterFunction=self._filterPeakLists,
                                                   mainWindow=self.mainWindow, grid=(n, 0))
        self.peakListPullDown = self.peakListPullDownCW.pulldownList
        n += 1
        buttonList = ButtonList(self, ['Cancel', 'Pick Restricted Peaks'], [self.reject, self._okButton], grid=(n, 0))

    def _cleanupDialog(self):
        if self.peakListPullDownCW:
            self.peakListPullDownCW.unRegister()

    def accept(self) -> None:
        self._cleanupDialog()
        return super().accept()

    def reject(self) -> None:
        self._cleanupDialog()
        return super().reject()

    def _filterPeakLists(self, pids):
        """
        update the peakLists pulldown so to don't restrict pick on the same source peakList.
        """
        currentPlPids = set([pk.peakList.pid for pk in self.current.peaks])
        filteredPids = []
        for pid in pids:
            if pid not in currentPlPids:
                filteredPids.append(pid)
        return filteredPids

    def _okButton(self):
        """
        delete diagonal peaks
        """
        peakList = self.project.getByPid(self.peakListPullDown.getText())
        if peakList is not None:
            for peak in self.current.peaks:
                # create a dict with (axisCode, positions), which defines where we want to restrict
                _positionCodeDict = dict(zip(peak.axisCodes, peak.position))
                # Pick the peaks
                peakList.restrictedPick(positionCodeDict=_positionCodeDict, doPos=True, doNeg=False)
        self.accept()


if __name__ == "__main__":
    from ccpn.ui.gui.widgets.Application import TestApplication


    app = TestApplication()
    popup = RestrictedPeakPickPopup()  #mainWindow=mainWindow)
    popup.show()
    popup.raise_()
    # app.start()
