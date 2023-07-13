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
__dateModified__ = "$dateModified: 2023-07-13 12:22:20 +0100 (Thu, July 13, 2023) $"
__version__ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: CCPN $"
__date__ = "$Date: 2022-02-02 14:08:56 +0000 (Wed, February 02, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================

import math
from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.ui.gui.widgets.MessageDialog import showWarning
import ccpn.ui.gui.widgets.CompoundWidgets as cw
from ccpn.ui.gui.widgets.PulldownListsForObjects import SpectrumPulldown, PeakListPulldown


DefaultTolerance = 0.05
DefaultIsotopeCodes = '1H'
PriorityExpTypeSpectra = ['H[C]_H.through-space']  # show first on the list spectra with this ExpType


class DeleteDiagonalPeaksPopup(CcpnDialogMainWidget):

    def __init__(self, parent=None, mainWindow=None, strip=None, title='Delete Diagonal Peaks', **kw):
        super().__init__(parent, setLayout=True, windowTitle=title, **kw)

        if mainWindow:
            self.mainWindow = mainWindow
            self.application = mainWindow.application
            self.current = self.application.current
            self.project = mainWindow.project
        else:
            self.mainWindow = self.application = self.current = self.project = None

        self._createWidgets()

        # enable the buttons
        self.tipText = ''
        self.setOkButton(callback=self._okButton, tipText=self.tipText, text='Delete Peaks', enabled=True)
        self.setCancelButton(callback=self.reject, tipText='Cancel', text='Cancel')
        self.setDefaultButton(self.CANCELBUTTON)

        # initialise the buttons and dialog size
        self._postInit()
        self._okButton = self.dialogButtons.button(self.OKBUTTON)

    def _createWidgets(self):
        row = 0
        self.spectraPullDownCW = SpectrumPulldown(self.mainWidget, mainWindow=self.mainWindow,
                                                  callback=self._spectrumSelectionCallback,
                                                  grid=(row, 0))
        self.spectraPullDown = self.spectraPullDownCW.pulldownList

        row += 1
        self.peakListPullDownCW = PeakListPulldown(self.mainWidget, mainWindow=self.mainWindow,
                                                   filterFunction=self._filterPeakLists,
                                                   grid=(row, 0))
        self.peakListPullDown = self.peakListPullDownCW.pulldownList
        self._selectLastPeakList()
        row += 1
        self.toleranceCw = cw.ScientificSpinBoxCompoundWidget(self.mainWidget, labelText='Tolerance (ppm)',
                                                              mainWindow=self.mainWindow,
                                                              value=DefaultTolerance, grid=(row, 0))
        self.toleranceSpinBox = self.toleranceCw.scientificSpinBox
        self._selectSpectraByPriority()

    def _spectrumSelectionCallback(self, selected):
        """
        update the peakLists pulldown based on the selected spectrum. Pre-select last peakList as default.
        """
        plPids = []
        spectrum = self.project.getByPid(selected)
        if spectrum is not None:
            for pl in spectrum.peakLists:
                plPids.append(pl.pid)
        self.peakListPullDown.setData(plPids)
        self._selectLastPeakList()

    def _selectSpectraByPriority(self):

        spPids = self.spectraPullDownCW.getTexts()
        spectra = [self.project.getByPid(spPid) for spPid in spPids]
        prioritySpectraPids = []
        for sp in spectra:
            if sp.experimentType in PriorityExpTypeSpectra:
                prioritySpectraPids.append(sp.pid)
            elif sp.dimensionCount > 2:
                prioritySpectraPids.append(sp.pid)

        if prioritySpectraPids:
            self.spectraPullDown.select(prioritySpectraPids[-1])

    def _filterPeakLists(self, pids):
        """
        update the peakLists pulldown based on the selected spectrum. Pre-select last peakList as default.
        """
        filteredPids = []
        selectedSpectrumPid = self.spectraPullDown.getText()
        spectrum = self.project.getByPid(selectedSpectrumPid)
        if spectrum is not None:
            for pl in spectrum.peakLists:
                if pl.pid in pids:
                    filteredPids.append(pl.pid)
        return filteredPids

    def _selectLastPeakList(self):
        if (plPids := self.peakListPullDownCW.getTexts()):
            self.peakListPullDown.select(plPids[-1])

    def _okButton(self):
        """
        delete diagonal peaks
        """
        tolerance = self.toleranceSpinBox.value()
        pl = self.project.getByPid(self.peakListPullDown.getText())
        if pl is not None:
            spectrum = pl.spectrum
            # # Find the 1H (ie. the diagonal) diagonal dimensions that we want to compare
            dims = [dimIdx for dimIdx, ic in zip(spectrum.dimensionIndices, spectrum.isotopeCodes) if ic == DefaultIsotopeCodes]
            # For the 13-noesy, the result of the prevous line would be:  [0,1]
            if len(dims) == 2:
                dimIdx_1, dimIdx_2 = dims[0], dims[1]
                peaksToDelete = []
                for peak in pl.peaks:
                    if math.fabs(peak.ppmPositions[dimIdx_1] - peak.ppmPositions[dimIdx_2]) < tolerance:
                        # proton dimensions approx the same
                        peaksToDelete.append(peak)
                self.project.deleteObjects(*peaksToDelete)
            else:
                showWarning('Not implemented', 'Cannot find diagonal peaks for selected spectra.')
        self.accept()

    def _cleanupDialog(self):
        if self.spectraPullDownCW:
            self.spectraPullDownCW.unRegister()
        if self.peakListPullDownCW:
            self.peakListPullDownCW.unRegister()


def main():
    from ccpn.ui.gui.widgets.Application import TestApplication

    # don't delete 'app', is needed to keep handle to dialog
    app = TestApplication()
    popup = DeleteDiagonalPeaksPopup()  #mainWindow=mainWindow)
    popup.exec_()


if __name__ == "__main__":
    main()
