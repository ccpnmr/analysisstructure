
"""
Alpha version of a popup for setting up a structure calculation using Xplor-NIH calculations.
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
__modifiedBy__ = "$modifiedBy: eliza $"
__dateModified__ = "$dateModified: 2024-10-25 12:57:22 +0100 (Fri, October 25, 2024) $"
__version__ = "$Revision: 3.2.7 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: CCPN $"
__date__ = "$Date: 2021-04-27 16:04:57 +0100 (Tue, April 27, 2021) $"
#=========================================================================================
# Start of code
#=========================================================================================

import os
from functools import partial

from PyQt5 import QtCore, QtGui, QtWidgets

import ccpn.ui.gui.widgets.CompoundWidgets as cw
from ccpn.ui.gui.widgets.PulldownListsForObjects import PeakListPulldown, ChemicalShiftListPulldown, ChainPulldown
from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.ui.gui.widgets.ListWidget import ListWidgetPair
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.lib.GuiPath import PathEdit
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.ui.gui.widgets import CheckBox
from ccpn.ui.gui.widgets import Entry
from ccpn.ui.gui.widgets.HLine import LabeledHLine
from ccpn.ui.gui.widgets.FileDialog import ExecutablesFileDialog
from ccpn.ui.gui.widgets.FileDialog import OtherFileDialog
from ccpn.ui.gui.widgets.MessageDialog import showWarning
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.popups.PreferencesPopup import PreferencesPopup

from ccpn.framework.Application import getApplication
from ccpn.framework.Preferences import getPreferences, XPLOR_NIH_PATH,TALOS_PATH

from ccpn.core.lib.ContextManagers import catchExceptions

class SetupXplorStructureCalculationPopup(CcpnDialogMainWidget):
    """
    Set up the Xplor calculation
    """
    FIXEDWIDTH = True
    FIXEDHEIGHT = False

    _GREY = '#888888'

    title = 'Setup Xplor_nih Structure Calculation (Alpha)'

    def __init__(self, parent=None, mainWindow=None, title=title,  **kwds):
        super().__init__(parent, setLayout=True, windowTitle=title,
                         size=(500, 10), minimumSize=None, **kwds)

        if mainWindow:
            self.mainWindow = mainWindow
            self.application = mainWindow.application
            self.current = self.application.current
            self.project = mainWindow.project
        else:
            self.mainWindow = None
            self.application = None
            self.current = None
            self.project = None

        self._createWidgets()

        # enable the buttons
        # self.tipText = ''
        # self.setOkButton(callback=self._okCallback, tipText =self.tipText, text='Setup', enabled=True)
        self.setCloseButton(callback=self.reject, tipText='Close')
        self.setDefaultButton(CcpnDialogMainWidget.CLOSEBUTTON)

    def _createWidgets(self):
        """Create the widgets"""
        _height = 30
        row = -1

        row += 1

        topFrame = Frame(self.mainWidget, grid=(row, 0), gridSpan=(1, 2), setLayout=True)
        Label(topFrame,
              text='This setup is compatible with Xplor-NIH versions 3.5, 3.7, 3.7.0.1, 3.8 and 3.9.\n  '
                   ,
              grid=(0, 0), gridSpan=(1, 2), bold = True)

        row += 1

        topFrame = Frame(self.mainWidget, grid=(row, 0), gridSpan=(1, 2), setLayout=True)
        Label(topFrame,
              text='With 2D spectra please use Xplor-NIH versions ≥ 3.8.\n  '
                   '\nFor Apple M-series processor with 2D data we recommend using Xplor-NIH version 3.8.\n  ',
              grid=(0, 0), gridSpan=(1, 2))

        # row += 1
        #
        # topFrame = Frame(self.mainWidget, grid=(row, 0), gridSpan=(1, 2), setLayout=True)
        # Label(topFrame,
        #       text='This setup is compatible with Xplor-NIH versions 3.5, 3.7, 3.7.0.1, 3.8 and 3.9.\n  '
        #            '\nWith 2D spectra please use Xplor-NIH versions ≥ 3.8.\n  '
        #            '\nFor Apple M-series processor with 2D data we recommend using Xplor-NIH version 3.8.\n  ',
        #       grid=(0, 0), gridSpan=(1, 2), bold = True)

        # row += 1
        # self.pathLabel = Label(self.mainWidget, text="Xplor Run Directory", grid=(row, 0))
        # self.pathData = PathEdit(self.mainWidget, grid=(row, 1), vAlign='t', )
        # self.pathDataButton = Button(self.mainWidget, grid=(row, 2), callback=self._getPathFromDialog,
        #                                    icon='icons/directory', hPolicy='fixed')

        row += 1
        runFrame = Frame(self.mainWidget, grid=(row, 0), gridSpan=(1, 2), setLayout=True)

        Label(runFrame, text="Run name", grid=(0, 0), hAlign='right' )
        self.runName = Entry.Entry(runFrame, grid=(0, 1))
        self.runName.set('run')

        #row += 1
        Label(runFrame, text="Run number", grid=(0, 2), hAlign='right')
        self.runEntry = Entry.IntEntry(runFrame, grid=(0, 3))
        self.runEntry.set(1)

        Label(runFrame, text="Use timestamp", grid=(0, 4), hAlign='right')
        self.useTimeStamp = CheckBox.CheckBox(runFrame, grid=(0, 5), checked=True)
        self.useTimeStamp.setEnabled(True)

        #row += 1
        #Label(self.mainWidget, text="State", grid=(row, 0), hAlign='right')
        #doneFrame = Frame(self.mainWidget, grid=(row, 1), gridSpan=(1,2), setLayout=True)
        #self.setupDone = CheckBox.CheckBox(doneFrame, grid=(0, 0), text='setup done', checked=False)
        #self.setupDone.setEnabled(False)
        #self.calculationDone = CheckBox.CheckBox(doneFrame, grid=(0, 1), text='calculated', checked=False)
        #self.calculationDone.setEnabled(False)
        #elf.processDone = CheckBox.CheckBox(doneFrame, grid=(0, 2), text='processed', checked=False)
        #self.processDone.setEnabled(False)
        #self.importDone = CheckBox.CheckBox(doneFrame, grid=(0, 3), text='imported', checked=False)
        #self.importDone.setEnabled(False)

        # settings
        row += 1
        LabeledHLine(self.mainWidget, text='Settings', grid=(row,0), gridSpan=(1,2),
                     style='DashLine', colour=self._GREY)

        row += 1
        # create a frame to put the Xplor/Talos information
        self._pathsFrame = Frame(self.mainWidget, grid=(row, 0), gridSpan=(1, 2), setLayout=True)
        self._setPathWidgetsFromPreferences()
        self._updatePathWidgetsFromPreferences()

        # row += 1
        # Label(self.mainWidget, text="xplor_nih path", grid=(row, 0), hAlign='right')
        # self.xplorPath = Entry.Entry(self.mainWidget, grid=(row, 1), editable=True)
        # self.xplorPath.set(_preferences.get(XPLOR_NIH_PATH))
        # Button(self.mainWidget, grid=(row, 2), icon='icons/directory', hPolicy='fixed',
        #        callback=self._openPreferencesPopup
        #        )
        #
        # row += 1
        # Label(self.mainWidget, text="talosN path", grid=(row, 0), hAlign='right')
        # self.talosnPath = Entry.Entry(self.mainWidget, grid=(row, 1), editable=True)
        # self.talosnPath.set(_preferences.get(TALOS_PATH))
        # Button(self.mainWidget, grid=(row, 2), icon='icons/directory', hPolicy='fixed',
        #        callback=self._openPreferencesPopup
        #        )

        row += 1
        coreFrame = Frame(self.mainWidget, grid=(row, 0), gridSpan=(1,2), setLayout=True)
        self.checkLabel = Label(coreFrame, text="Use multicore CPU", grid=(row, 0), hAlign='right')
        self.useMulticore = CheckBox.CheckBox(coreFrame, grid=(row, 1))

        self.entryLabel = Label(coreFrame, text="Number of CPU Cores", grid=(row, 2), hAlign='right')
        self.numberOfCores = Entry.IntEntry(coreFrame, grid=(row, 3))
        self.numberOfCores.set(os.cpu_count())

        # input data
        row += 1
        LabeledHLine(self.mainWidget, text='Input data', grid=(row,0), gridSpan=(1,2),
                     style='DashLine', colour=self._GREY)

        if len(self.project.chains) == 0:
            # no chains in project raise warning
            MessageDialog.showWarning(self.title, 'Project contains no chains')

        if len(self.project.chains) == 1:
            row += 1
            chainNotifyframe = Frame(self.mainWidget, grid=(row, 0), gridSpan=(1, 2), setLayout=True)
            Label(chainNotifyframe, text="-- Chain "+self.project.chains[0].name+" will be added to NEF file --",
                  grid=(row, 0),
                  hAlign='center',
                  bold = True,
                  textColour='#008000')


        if len(self.project.chains) > 1:
            row += 1
            self.chainLabel = Label(self.mainWidget, text='Chains:', grid=(row, 0), hAlign='right')
            self.chainWidget = ListWidgetPair(self.mainWidget, grid=(row, 1), gridSpan=(1, 1))
            self.chainWidget.setMinimumHeight(50)

        row += 1
        self.plsLabel = Label(self.mainWidget, text='PeakLists:', grid=(row, 0),  hAlign='right')
        self.plsWidget = ListWidgetPair(self.mainWidget, grid=(row, 1), gridSpan=(1,1))
        self.plsWidget.setMinimumHeight(100)

        row += 1
        cslNotifyFrame = Frame(self.mainWidget, grid=(row, 0), gridSpan=(1, 2), setLayout=True)
        self.cslNotificationLabel = Label(cslNotifyFrame,
                                          text='-- Chemical Shift Lists will be added for selected peakLists --',
                                          grid=(row, 0),
                                          hAlign='center',
                                          bold = True,
                                          textColour='#008000')


        row += 1
        LabeledHLine(self.mainWidget, text='Actions', grid=(row,0), gridSpan=(1,2),
                         style='DashLine', colour=self._GREY)


        row += 1
        self.setupButton = Button(self.mainWidget, grid=(row, 1), text='Setup', callback=self._setupXplorCalculation,
                                  hPolicy='expanding')
        self.setupButton.setFixedHeight(_height)

        self._populateWsFromProjectInfo()

    def _setPathWidgetsFromPreferences(self):
        """Create widgets for preferences.
        """
        _preferences = getPreferences()
        row = 0
        self._pathsSetLabel = Label(self._pathsFrame, text="-- Xplor & Talos paths are set --",
                                    grid=(row, 0),
                                    hAlign='centre', bold=True)
        self._pathsButton = Button(self._pathsFrame, grid=(row, 1), gridSpan=(3, 1),
                                   icon='icons/gearbox', hPolicy='fixed',
                                   callback=self._openPreferencesPopup)
        row += 1
        self._pathXplor = Label(self._pathsFrame, text="Please set xplor_nih path in preferences... ",
                                grid=(row, 0), hAlign='right')
        row += 1
        self._pathTalos = Label(self._pathsFrame, text="Please set Talos path in preferences... ",
                                grid=(row, 0), hAlign='right')

    def _updatePathWidgetsFromPreferences(self):
        """Set the widget's visibility depending on whether the correct setups are applied in preferences.
        """
        _preferences = getPreferences()
        if ((_preferences.get(XPLOR_NIH_PATH) and len(_preferences.get(XPLOR_NIH_PATH)) > 4) and
                (_preferences.get(TALOS_PATH) and len(_preferences.get(TALOS_PATH)) > 4)):
            self._pathsSetLabel.setVisible(True)
            self._pathXplor.setVisible(False)
            self._pathTalos.setVisible(False)
        else:
            self._pathsSetLabel.setVisible(False)
            if not _preferences.get(XPLOR_NIH_PATH) or len(_preferences.get(XPLOR_NIH_PATH)) <= 4:
                self._pathXplor.setVisible(True)
            if not _preferences.get(TALOS_PATH) or len(_preferences.get(TALOS_PATH)) <= 4:
                self._pathTalos.setVisible(True)

    def _openPreferencesPopup(self):
        """Open the preferences popup to adjust the executable paths
        """
        _preferences = getPreferences()
        popup = PreferencesPopup(parent=self.mainWindow, mainWindow=self.mainWindow)
        popup.tabWidget.setCurrentIndex(3)
        popup.exec_()
        # reset the widgets from the updated preferences
        self._updatePathWidgetsFromPreferences()
        # self.xplorPath.set(_preferences.get(XPLOR_NIH_PATH))
        # self.talosnPath.set(_preferences.get(TALOS_PATH))

    def _populateWsFromProjectInfo(self):
        if self.project:
            #self.cslWidget.selectFirstItem()
            #self.mcWidget.selectFirstItem()

            thruSpacePKL = []
            for pklist in self.project.peakLists:
                for mag in pklist.spectrum.magnetisationTransfers:
                    if mag.transferType == 'through-space':
                        thruSpacePKL.append(pklist)
                        break


            self.plsWidget._populate(self.plsWidget.leftList, thruSpacePKL) #self.project.peakLists)

            if len(self.project.chains)>1:
                self.chainWidget._populate(self.chainWidget.leftList, self.project.chains)

    def _getPathFromDialog(self):
        dialog = OtherFileDialog(parent=self.mainWindow, _useDirectoryOnly=True,)
        dialog._show()
        path = dialog.selectedFile()
        if path:
            self.pathData.setText(str(path))

    def _setupXplorCalculation(self):
        """Clicked 'setup': set up the calculation
        """
        from  ccpn.AnalysisStructure.lib.runManagers.XplorNihRunManager import XplorNihRunManager

        if self.project is None:
            raise RuntimeError('Undefined project')

        runName = self.runName.get()
        runID = self.runEntry.get()
        useTimeStamp = self.useTimeStamp.get()


        if len(self.project.chains) > 1:
            chains = self.chainWidget.rightList.getTexts()
        else:
            chains = [chn.pid for chn in self.project.chains]

        plsPids = self.plsWidget.rightList.getTexts()

        tmp =[]

        csList = []
        for pl in plsPids:
            pkl = self.project.getByPid(pl)

            countNoVol = 0

            for pk in pkl.peaks:
                if (pk.volume == 0) or (pk.volume is None):
                    countNoVol +=1
            if countNoVol>0:
                msg = 'Peaklist ' + pkl.pid + ' contains ' + str(countNoVol) + \
                      ' peak(s) with no volume. \n' + \
                      '\n This may cause calculation errors.'
                MessageDialog.showWarning(self.title, msg)
                return

            csList.append(pkl.chemicalShiftList)
        csList = list(set(csList))
        #csList = self.cslWidget.getSelectedObject()

        #if not csList:
        #    MessageDialog.showWarning(self.title, 'Please select a ChemicalShiftList first')
        #    return
        if not chains:
            MessageDialog.showWarning(self.title, 'Please select a Chain first')
            return
        if not plsPids:
            MessageDialog.showWarning(self.title, 'Please include at least one PeakList')
            return

        # set up the calculation
        # xplorPath = self.xplorPath.get()
        # talosnPath = self.talosnPath.get()

        myRun = XplorNihRunManager(project = self.project,
                                   runName = runName, runId =runID,
                                   # xplorPath=xplorPath, talosnPath=talosnPath
                                   )
        myRun.chemicalShiftList = csList
        myRun.chain = [self.project.getByPid(chn) for chn in chains]
        myRun.peakLists = [self.project.getByPid(pl) for pl in plsPids]

        myRun.useMulticore = self.useMulticore.isChecked()
        myRun.numberOfCores = self.numberOfCores.get()


        # if self.doRefine.isChecked():
        #     myRun.doRefine = True
        #     myRun.refinePath = self.pathData.get()
        #     myRun.appendRefine = self.appendRefine.isChecked()
        #     myRun.refineStructures = int(self.numberOfStructures.get())
        #     myRun.returnFraction = int(self.returnStructures.get())/int(self.numberOfStructures.get())
        #     myRun.refinementSteps  = 50 # int(self.refineSteps.get())

        with catchExceptions(errorStringTemplate=self.title + '\n%s'):
            with MessageDialog.progressManager(self, f'Setting-up {myRun.runPath}'):
                _runDir = myRun.setupCalculation(useTimeStamp=useTimeStamp)

            myRun.saveState()

            #self.setupDone.set(myRun.setupDone)
            #self.setupButton.setEnabled(not myRun.setupDone)

            MessageDialog.showInfo(self.title,
                                   f'Created directory {_runDir}\n\nPlease run "{myRun.scriptPath}" in there'
                                   )


if __name__ == '__main__':
    from ccpn.ui.gui.widgets.Application import newTestApplication
    from ccpn.framework.Application import getApplication


    _app = newTestApplication()
    application = getApplication()

    popup = SetupXplorStructureCalculationPopup()
    popup.exec_()
