"""
Alpha version of a popup for processing a structure calculation using Cyana calculations.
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
__dateModified__ = "$dateModified: 2024-11-05 10:49:30 +0000 (Tue, November 05, 2024) $"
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
import json
from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.lib.GuiPath import PathEdit
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.ui.gui.widgets import CheckBox
from ccpn.ui.gui.widgets import Entry
from ccpn.ui.gui.widgets.HLine import LabeledHLine
from ccpn.ui.gui.widgets.FileDialog import OtherFileDialog, ProjectFileDialog
from ccpn.ui.gui.widgets.MessageDialog import showWarning
from ccpn.framework.Preferences import getPreferences, CYANA_PATH
from ccpn.AnalysisStructure.lib.runManagers.CyanaRunManager import CyanaRunManager
from ccpn.util.Path import aPath

class ProcessCyanaCalculationFolderPopup(CcpnDialogMainWidget):
    """
    Process the XCyanaStructure calculation run by
    - performing a cleanup
    - creating an structure ensemble
    - (optionally) generating the violations nef file
    """
    FIXEDWIDTH = True
    FIXEDHEIGHT = False

    _GREY = '#888888'

    title = 'Process Cyana Structure Calculation'

    def __init__(self, parent=None, mainWindow=None, title=title,  **kwds):

        super().__init__(parent, setLayout=True, windowTitle=title,
                         size=(500, 10), minimumSize=None, **kwds)

        if mainWindow:
            self.mainWindow = mainWindow
            self.application = mainWindow.application
            self.current = self.application.current
            self.project = mainWindow.project
            self.stateJsonPath = os.path.join(self.project.path, "state", "calculationManagerState.json")


        else:
            self.mainWindow = None
            self.application = None
            self.current = None
            self.project = None
            self.stateJsonPath = None

        self._createWidgets()

        self.setCloseButton(callback=self.reject, tipText='Close')
        self.setDefaultButton(CcpnDialogMainWidget.CLOSEBUTTON)

    def load_from_json(self, file_path):
        """
        Load a dictionary from a JSON file.
        Returns: a dict
        If the file doesn't exist, returns an empty dictionary.
        """
        if os.path.exists(file_path):
            with open(file_path, 'r') as json_file:
                data = json.load(json_file)
            return data
        else:
            # If the file doesn't exist, return an empty dictionary
            return {}

    def _loadSavedState(self):
        """
        Load state info from the json created dict.
        """

        if self.stateJsonPath and os.path.exists(self.stateJsonPath):
            loaded_data = self.load_from_json(self.stateJsonPath)

            # Check if keys exist before accessing
            if 'runName' in loaded_data:
                self.runName.set(loaded_data['runName'])
            if 'runEntry' in loaded_data:
                self.runId.set(loaded_data['runEntry'])
            if 'multicore' in loaded_data:
                self.useParallel.setChecked(loaded_data['multicore'])
            if 'cpuCores' in loaded_data:
                self.numberOfCores.set(int(loaded_data['cpuCores']))

    def _createWidgets(self):
        """Make the widgets
        """
        _height = 30
        row = 0
        self.pathLabel = Label(self.mainWidget, text="Cyana Run Directory", grid=(row, 0), hAlign='right')
        self.pathData = PathEdit(self.mainWidget, grid=(row, 1), vAlign='t', editable=False)
        self.pathData.setMinimumWidth(400)
        _b = Button(self.mainWidget, grid=(row, 2), callback=self._getPathFromDialog,
                    icon='icons/directory', hPolicy='fixed')
        _b.setFixedHeight(_height)

        row += 1
        Label(self.mainWidget, text="Run name", grid=(row, 0), hAlign='right' )
        self.runName = Entry.Entry(self.mainWidget, grid=(row, 1), editable=False)

        row += 1
        Label(self.mainWidget, text="Run number", grid=(row, 0), hAlign='right')
        self.runId = Entry.IntEntry(self.mainWidget, grid=(row, 1), editable=False)

        # settings
        row += 1
        row += 1
        LabeledHLine(self.mainWidget, text='Settings', grid=(row,0), gridSpan=(1,2),
                     style='DashLine', colour=self._GREY)

        row += 1
        Label(self.mainWidget, text="Cyana path", grid=(row, 0), hAlign='right')
        self.cyanaPath = Entry.Entry(self.mainWidget, grid=(row, 1), editable=False)

        row += 1
        self.checkLabel = Label(self.mainWidget, text="Use multicore CPU", grid=(row, 0), hAlign='right')
        self.useParallel = CheckBox.CheckBox(self.mainWidget, grid=(row, 1))
        self.useParallel.setEnabled(False)

        row += 1
        self.entryLabel = Label(self.mainWidget, text="Number of CPU Cores", grid=(row, 0), hAlign='right')
        self.numberOfCores = Entry.IntEntry(self.mainWidget, grid=(row, 1), editable=False)

        row += 1
        self.processButton = Button(self.mainWidget, grid=(row, 1), text='Process',
                                    callback=self._processCyanaCalculation,
                                    hPolicy='expanding')
        self.processButton.setFixedHeight(_height)

        self._loadSavedState()


        # Try to set a sensible initial path by finding the most recent cyana run
        _path = self.project.application.dataPath / CyanaRunManager._RUN_TYPE
        _runs = [str(p) for p in _path.glob('*') \
                 if p.is_dir() and (p / CyanaRunManager._JSON_FILE).exists()]
        _runs.sort()
        if len(_runs) > 0:
            self.pathData.setText(str(_runs[-1]))
            self._loadRunData()

    def _getPathFromDialog(self):
        """Select a new path from using a dialog
        """

        if self.pathData.get() is None:
            _path = self.project.application.dataPath / CyanaRunManager._RUN_TYPE
        else:
            _path = self.pathData.get()

        dialog = ProjectFileDialog(parent=self.mainWindow, directory=str(_path))
        dialog._show()

        if (path := dialog.selectedFile()) is not None:
            self.pathData.setText(str(path))
            self._loadRunData()

    def _loadRunData(self):
        """Load the data from json file in pathData"""
        _path = self.pathData.get()
        if not _path:
            showWarning(self.title, 'Path is undefined')
            return

        _path = aPath(_path)
        if not _path.exists():
            showWarning(self.title, f'Path {_path} not found')
            return

        _jsonPath = _path / CyanaRunManager._JSON_FILE
        if not _jsonPath.exists():
            showWarning(self.title, f'Json file {_jsonPath} not found')
            return

        myRun = CyanaRunManager(project=self.project)
        myRun.restoreState(runPath=_path)

        self.runName.set(myRun.runName)
        self.runId.set(myRun.runId)
        self.cyanaPath.set(str(myRun._cyanaPath))
        self.useParallel.set(myRun.useParallel)
        self.numberOfCores.set(myRun.numberOfCores)

        self.processButton.setEnabled(True)

    def _processCyanaCalculation(self):
        """Clicked 'Process': process the calculation files"""
        if not self.project:
            raise RuntimeError('Project is not defined')

        pathRun = self.pathData.get()
        if not pathRun:
            MessageDialog.showWarning(self.title, 'Please define the path to Cyana run data directory')
            return

        runName = self.runName.getText()
        runID = int(self.runId.getText())

        # Process the calculation
        myRun = CyanaRunManager(project=self.project, runName=runName, runId=runID)
        myRun._runPath = self.pathData.get()

        myRun.processCalculation()

        MessageDialog.showInfo(self.title, f'Processed directory {myRun.runPath}')

if __name__ == '__main__':
    from ccpn.framework.Application import getApplication

    application = getApplication()
    popup = ProcessCyanaCalculationFolderPopup(mainWindow=mainWindow)
    popup.exec_()

