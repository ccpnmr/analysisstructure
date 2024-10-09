"""
Module Documentation here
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
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2024-10-09 14:48:46 +0100 (Wed, October 09, 2024) $"
__version__ = "$Revision: 3.2.7 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Ed Brooksbank $"
__date__ = "$Date: 2022-11-22 16:12:24 +0100 (Tue, November 22, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================

import typing
import re
from functools import partial, reduce
from operator import add
from PyQt5 import QtWidgets, QtCore, QtGui

from ccpn.core.ViolationTable import ViolationTable
from ccpn.core.lib import Pid
from ccpn.core.lib.Notifiers import Notifier
from ccpn.core.lib.ContextManagers import progressHandler
from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.ui.gui.widgets.MoreLessFrame import MoreLessFrame
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.Frame import ScrollableFrame
from ccpn.ui.gui.widgets.CompoundWidgets import PulldownListCompoundWidget, EntryCompoundWidget, LabelCompoundWidget
from ccpn.ui.gui.widgets.PulldownListsForObjects import RestraintTablePulldown
from ccpn.ui.gui.widgets.MessageDialog import showWarning
from ccpn.ui.gui.widgets.TextEditor import TextEditor
from ccpn.ui.gui.lib.DynamicSizeAdjust import dynamicSizeAdjust
from ccpn.ui.gui.lib.Validators import LineEditValidatorCoreObjectMergeName
from ccpn.ui.gui.lib.alignWidgets import alignWidgets
from ccpn.util.AttrDict import AttrDict
from ccpn.util.Logging import getLogger
from ccpn.AnalysisStructure.lib.CalculateRestraintAnalysisData import calculateRestraintAnalysisData


LineEditsMinimumWidth = 195
DEFAULTSPACING = 3
DEFAULTMARGINS = (14, 14, 14, 14)
DEFAULT_RUNNAME = 'summary'

# Set some tooltip texts
_RESTRAINTTABLE = 'restraintTable'
_VIOLATIONTABLE = 'violationTable'
_VIOLATIONRESULT = 'violationResult'
_RUNNAME = 'runName'
_VIOLATIONNAME = 'violationName'


#=========================================================================================
# Restraint Analysis Widget
#=========================================================================================

class RestraintAnalysisWidget(ScrollableFrame):
    buttonFeedback = QtCore.pyqtSignal(bool)
    changeWidth = QtCore.pyqtSignal()

    def __init__(self, parent, mainWindow=None, notifierBase=None, *args, **kwds):
        super().__init__(parent, *args, **kwds)

        # Derive application, project, and current from mainWindow
        self.mainWindow = mainWindow
        if mainWindow:
            self.application = mainWindow.application
            self.project = mainWindow.application.project
            self.current = mainWindow.application.current
        else:
            self.application = self.project = self.current = None

        # set up object to pass information to the main plugin
        self.obj = AttrDict()

        # set up the widgets
        self._setWidgets()
        self._populate()

        self._notifiersEnabled = bool(notifierBase)
        if self._notifiersEnabled:
            self._registerNotifiers(notifierBase)

    def _setWidgets(self):
        """Set up the mainwidgets
        """
        parent = self
        row = 0
        Label(parent, text='Create Restraint Analysis Data', bold=True, grid=(row, 0))

        row += 1
        self._rTable = RestraintTablePulldown(parent=parent,
                                              mainWindow=self.mainWindow,
                                              labelText='RestraintTable',
                                              grid=(row, 0), gridSpan=(1, 2),
                                              showSelectName=True,
                                              minimumWidths=(250, 100),
                                              sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                              callback=self._selectRTableCallback)

        row += 1
        # only needs to be populated by the restraint-table pulldown
        self._vTable = PulldownListCompoundWidget(parent=parent,
                                                  mainWindow=self.mainWindow,
                                                  labelText="Source ViolationTable",
                                                  grid=(row, 0), gridSpan=(1, 2),
                                                  minimumWidths=(250, 100),
                                                  sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                                  callback=self._selectVTableCallback)

        row += 1
        self._outputName = EntryCompoundWidget(parent=parent,
                                               mainWindow=self.mainWindow,
                                               labelText="Output Name",
                                               grid=(row, 0), gridSpan=(1, 2),
                                               minimumWidths=(250, 100),
                                               sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
                                               callback=None,
                                               compoundKwds={'backgroundText': '> Enter name <'},
                                               )
        # self._outputName.entry.returnPressed.connect(self.runGui)
        self._outputName.entry.textChanged.connect(self._updateLabel)

        row += 1
        self._outputLabel = LabelCompoundWidget(parent=parent,
                                                labelText="Output ViolationTable Name",
                                                grid=(row, 0), gridSpan=(1, 3),
                                                minimumWidths=(250, 100),
                                                )

        row += 1
        _frame = MoreLessFrame(parent, name='Output', showMore=False, grid=(row, 0), gridSpan=(1, 3))
        self._textEditor = TextEditor(_frame.contentsFrame, grid=(row, 0), gridSpan=(1, 3), enabled=True,
                                      addWordWrap=True)
        self._textEditor.setLineWrapMode(QtWidgets.QTextEdit.NoWrap)

        row += 1
        parent.getLayout().setColumnStretch(2, 2)

        if self.project:
            # populate the contents of the pulldown
            self._rTable.modifyTexts([rt.pid for rt in self.project.restraintTables])
        alignWidgets(parent)

    def _populate(self, name=None):
        """Populate the pulldowns from the project restraintTables
        """
        firstItemName = self._rTable.getFirstItemText()
        if firstItemName:
            # set the item in the pulldown
            self._rTable.select(firstItemName)
        self._outputName.setText(name or DEFAULT_RUNNAME)
        self._selectRTableCallback(firstItemName)

    def _registerNotifiers(self, notifierBase):
        """Add notifiers to handle violation-tables
        """
        self._violationNotifier = notifierBase.setNotifier(self.project,
                                                           [Notifier.CREATE, Notifier.DELETE, Notifier.CHANGE,
                                                            Notifier.RENAME],
                                                           ViolationTable.__name__, self._violationCallback,
                                                           onceOnly=True)

    def close(self) -> bool:
        """Clean up and close
        """
        if self._notifiersEnabled and self._violationNotifier:
            self._violationNotifier.unRegister()
        if self._rTable:
            self._rTable.unRegister()
        return super().close()

    @staticmethod
    def _restraintName(rTable, output):
        """Generate the violation-table name from the restraint-table and output name
        """
        return (rTable.name if rTable else '') + '_' + (output or '<output>')

    def _updateLabel(self):
        """Update the output violation-table name in the widget as the outpu name is edited
        """
        from time import sleep

        try:
            _rTable = self.project.getByPid(self._rTable.getText())
            _vTable = self.project.getByPid(self._vTable.getText())
            _runName = self._outputName.getText()

            while True:
                pid = self._restraintName(_rTable, _runName)
                uniqueName = ViolationTable._uniqueName(_rTable.structureData, pid)

                l1, l2 = _runName, ''
                if (run := re.search(f'.*(_\d+)$', _runName)):
                    start, end = run.regs[1]
                    l1, l2 = _runName[:start], _runName[start:]
                u2 = ''
                if (run := re.search(f'.*(_\d+)$', uniqueName)):
                    start, end = run.regs[1]
                    u2 = uniqueName[start:]
                if l2 == u2:
                    break
                _runName = l1 + u2

            name = Pid.Pid.new(ViolationTable.shortClassName,
                               _rTable.structureData.name if _rTable else '',
                               self._restraintName(_rTable, _runName)
                               )
            # fit the dialog to the change in size of the new label
            self.changeWidth.emit()

        except Exception:
            # ignore bad names
            name = ''

        self._outputLabel.setText(name)

    def _selectRTableCallback(self, pid, deleted=None):
        """Handle the callback from the restraintTable selection
        """
        if self.project and (resTable := self.project.getByPid(pid)):
            # add all violation tables to the pulldown
            _texts = ['> Select <'] + [vt.pid for vt in self.project.violationTables
                                       if not (deleted and vt in deleted) and
                                       vt.getMetadata(_VIOLATIONRESULT) is not True]
            self._vTable.modifyTexts(texts=_texts)
            # colour texts on linkage to current restraint-table
            self._setPulldownColours(self._vTable.pulldownList,
                                     [vt.pid for vt in self.project.violationTables
                                      if not (deleted and vt in deleted) and
                                      vt.getMetadata(_RESTRAINTTABLE) == pid and
                                      vt.getMetadata(_VIOLATIONRESULT) is not True])

            # set validator to check names in the parent structureData, bit of a hack
            _validator = LineEditValidatorCoreObjectMergeName(parent=self._outputName.entry,
                                                              target=resTable.structureData, klass=ViolationTable,
                                                              allowSpace=False, allowEmpty=False, warnRename=True)
            _validator.nameFromLineEdit = lambda value: f'{resTable.name if resTable else ""}_{value}'
            self._outputName.entry.setValidator(_validator)

            _validator.resetCheck()
            self._updateLabel()
            self.buttonFeedback.emit(False)

    def _selectVTableCallback(self, value=None):
        """Handle the callback from the restraintTable selection
        """
        if self.project and self.project.getByPid(value):
            self.buttonFeedback.emit(True)
        else:
            self.buttonFeedback.emit(False)

    def _violationCallback(self, data):
        """Re-populate the module
        """
        pid = self._rTable.getText()
        trigger = data[Notifier.TRIGGER]

        self._selectRTableCallback(pid, [data[Notifier.OBJECT]] if trigger == 'delete' else None)

    def _getValues(self):
        """Get the relevant information from the widgets
        """
        _rTable = self.project.getByPid(self._rTable.getText())
        _vTable = self.project.getByPid(self._vTable.getText())
        _runName = self._outputName.getText()
        _runLabel = self._outputLabel.getText()

        while True:
            pid = self._restraintName(_rTable, _runName)
            uniqueName = ViolationTable._uniqueName(_rTable.structureData, pid)

            l1, l2 = _runName, ''
            if (run := re.search(f'.*(_\d+)$', _runName)):
                start, end = run.regs[1]
                l1, l2 = _runName[:start], _runName[start:]
            u2 = ''
            if (run := re.search(f'.*(_\d+)$', uniqueName)):
                start, end = run.regs[1]
                u2 = uniqueName[start:]
            if l2 == u2:
                break
            _runName = l1 + u2

        _title = 'Create Restraint Analysis Data'
        if not (_rTable and _vTable):
            showWarning(_title, 'Please select from the pulldowns')
        elif not _runName:
            showWarning(_title, 'Please select output violationTable name')
        elif self._outputName.entry.validator().isValid == QtGui.QValidator.Invalid:
            # Acceptable/Intermediate allowed
            showWarning(_title, f'Output violationTable name contains bad characters, or name already exists.\n\n'
                                f'Check the existing violationTables in structureData {_rTable.structureData}')
        else:
            # create the data
            return {_RESTRAINTTABLE: _rTable,
                    _VIOLATIONTABLE: _vTable,
                    _RUNNAME       : self._restraintName(_rTable, _runName),
                    _VIOLATIONNAME : _runLabel
                    }

    @staticmethod
    def _setPulldownColours(combo, pids, color=None):
        """Colour the pulldown items if they belong to the supplied list
        """
        color = color or QtGui.QColor('dodgerblue')
        model = combo.model()
        _inds = [ii for ii, val in enumerate(combo.texts) if val in pids]
        for ind in range(len(combo.texts)):
            itm = model.item(ind)
            if ind in _inds:
                itm.setData(color, QtCore.Qt.ForegroundRole)
        # update the pulldown to match the selected item
        combo.update()


#=========================================================================================
# Restraint Analysis Popup
#=========================================================================================

class RestraintAnalysisPopup(CcpnDialogMainWidget):
    FIXEDWIDTH = False
    FIXEDHEIGHT = False
    BORDER_OFFSET = 20

    def __init__(self, parent=None, mainWindow=None, project=None, **kwds):
        # project is a 'dummy' argument to be compatible with the sideBar callback's

        super().__init__(parent, setLayout=True, margins=(10, 10, 10, 10),
                         windowTitle='Restraint Analysis Data', **kwds)

        self._parent = parent

        # Derive application, project, and current from mainWindow
        self.mainWindow = mainWindow
        if mainWindow:
            self.application = mainWindow.application
            self.project = mainWindow.application.project
            self.current = mainWindow.application.current
        else:
            self.application = self.project = self.current = None

        # set up the widgets
        self._setWidgets()
        self._populateWidgets()

        # set the dialog buttons
        self.setOkButton(callback=partial(self._applyChanges, True), text='Create and Close',
                         tipText='Create data and close dialog', enabled=False)
        self.setApplyButton(callback=partial(self._applyChanges, False), text='Create',
                            tipText='Create data and leave dialog open', enabled=False)
        self.setCloseButton(callback=self.reject, tipText='Close dialog')
        self.setDefaultButton(CcpnDialogMainWidget.CLOSEBUTTON)

    def _postInit(self):
        # initialise the buttons and dialog size
        super()._postInit()

        self._createCloseButton = self.dialogButtons.button(self.OKBUTTON)
        self._createButton = self.dialogButtons.button(self.APPLYBUTTON)
        self._closeButton = self.dialogButtons.button(self.CLOSEBUTTON)

        self._restraintAnalysisFrame.buttonFeedback.connect(self._updateButtons)
        self._restraintAnalysisFrame.changeWidth.connect(self._updateWidth)

    def _setWidgets(self):
        """Set up the widgets
        """
        self._restraintAnalysisFrame = RestraintAnalysisWidget(parent=self.mainWidget, mainWindow=self.mainWindow,
                                                               setLayout=True, grid=(0, 0), gridSpan=(1, 2))

        self._moreLessFrames = []
        for item in self.findChildren(MoreLessFrame):
            item.setCallback(self._resizeMoreLessFrame)
            # assume all are initially closed
            self._moreLessFrames.append(item)

        self._baseSize = self.sizeHint()
        for item in self._moreLessFrames:
            self._baseSize -= item.sizeHint()

    def _populateWidgets(self):
        """Populate widgets in the dialog
        """
        self._restraintAnalysisFrame._populate()

    def _cleanupDialog(self):
        """Clean up notifiers on closing
        """
        self._restraintAnalysisFrame.close()

    def _setCreateButtonEnabled(self, value: bool = True):
        self._createButton.setEnabled(value)
        self._createCloseButton.setEnabled(value)

    @QtCore.pyqtSlot(bool)
    def _updateButtons(self, state):
        """Update the state of the buttons from the restraint-widget
        """
        self._setCreateButtonEnabled(state)

    def _applyChanges(self, accept=True):
        """The apply button has been clicked
        If there is an error setting the values then popup an error message
        repopulate the settings
        """
        try:
            self._createSummary(accept)

        except Exception as es:
            showWarning(str(self.windowTitle()), str(es))
            if self.mainWindow.application._isInDebugMode:
                raise es

    def _guiLogger(self, *args):
        self._restraintAnalysisFrame._textEditor.append(*args)
        for arg in args:
            getLogger().debug(arg)

    def _busyFunc(self, options, accept):
        """Busy function to pass to the busy popup
        """
        if calculateRestraintAnalysisData(self.project, options, logger=self._guiLogger) and accept:
            return True

    def _createSummary(self, accept=False):
        # create the summary here
        if not (options := self._restraintAnalysisFrame._getValues()):
            return

        with progressHandler(title='Restraint Analysis Data',
                             text=f'Creating restraint analysis data:\n{options[_VIOLATIONNAME]} ...',
                             raiseErrors=False) as progress:

            # generator that yields a number of models and an iteration count for the progress-handler
            gen = calculateRestraintAnalysisData(self.project, options, logger=self._guiLogger)
            if mm := next(gen):
                progress.setRange(0, mm + 1)

                # iterator does the work
                for mm in gen:
                    progress.checkCancel()
                    if isinstance(mm, int):
                        progress.setValue(mm)

        if not progress.cancelled and accept:
            # only close if there were no errors and not cancelled
            self.accept()

        self._restraintAnalysisFrame._updateLabel()
        self._restraintAnalysisFrame._outputName.entry.validator().resetCheck()

    #=========================================================================================
    # Dynamic resizing
    #=========================================================================================

    def _updateWidth(self, moreLessFrame=None):
        """change the size as the moreLessFrames are opened/closed
        """
        # hide the scroll-bars during resizing
        self._restraintAnalysisFrame.setScrollBarPolicies(('never', 'never'))

        # create a single-shot - waits until gui is up-to-date before firing first iteration of size adjust
        QtCore.QTimer.singleShot(0, partial(dynamicSizeAdjust, widget=self, sizeFunction=self._targetSize,
                                            adjustWidth=True, completedFunction=self._resizeCompleted))

    def _resizeMoreLessFrame(self, moreLessFrame=None):
        """change the size as the moreLessFrames are opened/closed
        """
        # hide the scroll-bars during resizing
        self._restraintAnalysisFrame.setScrollBarPolicies(('never', 'never'))

        # create a single-shot - waits until gui is up-to-date before firing first iteration of size adjust
        QtCore.QTimer.singleShot(0, partial(dynamicSizeAdjust, widget=self, sizeFunction=self._targetSize,
                                            adjustWidth=True, adjustHeight=True,
                                            completedFunction=self._resizeCompleted))

    def _targetSize(self) -> typing.Optional[tuple]:
        """Get the size of the widget to match the popup to.

        Returns the size of the clicked tab, or None if there is an error.
        None will terminate the iteration.

        :return: size of target widget, or None.
        """
        try:
            # get the widths of the dialog and the current widget to match against
            moreLessSizes = reduce(add, (itm.sizeHint() for itm in self._moreLessFrames if not itm.contentsVisible),
                                   QtCore.QSize(0, 0))
            moreLessSizes.setWidth(0)

            # not sure why frame is not considering the visible state of the moreLessFrames
            targetSize = self._restraintAnalysisFrame.sizeHint() - \
                         moreLessSizes + \
                         QtCore.QSize(self.BORDER_OFFSET, 2 * self.BORDER_OFFSET)

            # match against the container - this is difference between widget and widget plus scrollbars
            sourceSize = self._restraintAnalysisFrame._scrollArea.size()

            return targetSize, sourceSize

        except Exception as es:
            getLogger().debug(f'error resizing {es}\n')

    def _resizeCompleted(self):
        """Executed when the dynamic-resize has completed
        """
        # enable the scroll-bars again
        self._restraintAnalysisFrame.setScrollBarPolicies(('asNeeded', 'asNeeded'))


#=========================================================================================
# Testing
#=========================================================================================

def main():
    from ccpn.ui.gui.widgets.Application import TestApplication

    app = TestApplication()
    popup = RestraintAnalysisPopup()

    popup.show()
    app.exec_()


if __name__ == '__main__':
    main()
