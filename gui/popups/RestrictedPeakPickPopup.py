"""
This functionality removes the diagonal (i.e. the H,H) peaks of a 3D-NOESY spectrum
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2023"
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
__dateModified__ = "$dateModified: 2023-09-27 15:41:04 +0100 (Wed, September 27, 2023) $"
__version__ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: CCPN $"
__date__ = "$Date: 2022-02-02 14:08:56 +0000 (Wed, February 02, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================

from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.ui.gui.widgets.MessageDialog import showWarning
from ccpn.ui.gui.widgets.PulldownListsForObjects import PeakListPulldown


PriorityExpTypeSpectra = ['H[C]_H.through-space']  # show first on the list spectra with this ExpType


class RestrictedPeakPickPopup(CcpnDialogMainWidget):

    def __init__(self, parent=None, mainWindow=None, title='Restricted PeakPick', **kw):
        super().__init__(parent, setLayout=True, windowTitle=title, **kw)
        self.mainWindow = mainWindow
        self.application = mainWindow.application
        self.project = mainWindow.application.project
        self.current = mainWindow.application.current

        self._createWidget()

        if len(self.current.peaks) == 0:
            showWarning('No current peaks', 'Select peak(s) to start Restricted Peak Pick on a target spectrum.')

        # enable the buttons
        txt = 'Pick Restricted Peaks'
        self.setOkButton(callback=self._okButton, tipText=txt, text=txt, enabled=True)
        self.setCancelButton(callback=self.reject, tipText='Cancel', text='Cancel')
        self.setDefaultButton(self.CANCELBUTTON)

        # initialise the buttons and dialog size
        self._postInit()
        self._okButton = self.dialogButtons.button(self.OKBUTTON)

    def _createWidget(self):
        row = 0
        self.peakListPullDownCW = PeakListPulldown(self.mainWidget, labelText='Target PeakList',
                                                   filterFunction=self._filterPeakLists,
                                                   mainWindow=self.mainWindow, grid=(row, 0))
        self.peakListPullDown = self.peakListPullDownCW.pulldownList

    def _cleanupDialog(self):
        if self.peakListPullDownCW:
            self.peakListPullDownCW.unRegister()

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


#=========================================================================================
# main
#=========================================================================================

def main():
    from ccpn.ui.gui.widgets.Application import TestApplication

    app = TestApplication()
    popup = RestrictedPeakPickPopup()  #mainWindow=mainWindow)
    popup.exec_()


if __name__ == "__main__":
    main()
