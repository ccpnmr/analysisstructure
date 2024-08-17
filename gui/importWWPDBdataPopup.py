"""
Alpha version of a popup for importing selected data from PDB XML reports.
"""
# =========================================================================================
# Licence, Reference and Credits
# =========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2022"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
# =========================================================================================
# Last code modification
# =========================================================================================
__modifiedBy__ = "$Author: Luca Mureddu $"
__dateModified__ = "$Date: 2021-04-27 16:04:57 +0100 (Tue, April 27, 2021) $"
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2022-07-15 17:20:11 +0100 (Fri, July 15, 2022) $"
__version__ = "$Revision: 3.1.0 $"
# =========================================================================================
# Created
# =========================================================================================
__author__ = "$Author: CCPN $"
__date__ = "$Date: 2021-04-27 16:04:57 +0100 (Tue, April 27, 2021) $"

# =========================================================================================
# Start of code
# =========================================================================================

import pandas as pd
import xml.etree.ElementTree as et

from PyQt5 import QtCore, QtGui, QtWidgets

from ccpn.ui.gui.widgets.PulldownListsForObjects import PeakListPulldown, ChemicalShiftListPulldown, ChainPulldown
from ccpn.ui.gui.popups.Dialog import CcpnDialogMainWidget
from ccpn.ui.gui.widgets.ListWidget import ListWidgetPair
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.lib.GuiPath import PathEdit
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.ui.gui.widgets import CheckBox, LineEdit
from ccpn.ui.gui.widgets.FileDialog import OtherFileDialog
from ccpn.ui.gui.widgets.HLine import LabeledHLine
from ccpn.ui.gui.widgets.PulldownListsForObjects import StructureDataPulldown

from ccpn.core.lib.ContextManagers import undoBlockWithoutSideBar, notificationEchoBlocking
from ccpn.core.DataTable import TableFrame

from ccpn.framework.Application import getApplication
from ccpn.framework.Version import applicationVersion

from ccpn.util.Path import aPath
# from sandbox.Geerten.NTdb.NTdbLib import getNefName
from ccpn.framework.lib.NTdb.NTdbDefs import getNTdbDefs

_ntDefs = getNTdbDefs()

if applicationVersion == '3.1.0':
    ccpnVersion310 = True
else:
    ccpnVersion310 = False


# application = getApplication()


# if application:
#     # Path for Xplor NIH executable. Those calculations are
#     # Local Mac:
#     #xplorPath='/Users/eliza/Projects/xplor-nih-3.2/bin/xplor'
#     xplorPath = application.preferences.externalPrograms.get('xplor')
#
#     # This is an example folder from Xplor NIH distribution with scripts necessary for running calculations
#     pathToXplorBinary = application.preferences.externalPrograms.get('xplor')
#     xplorRootDirectory = os.path.dirname(os.path.dirname(pathToXplorBinary))
#     pathToens2pdb = os.path.join(xplorRootDirectory, 'bin','ens2pdb')


    def _getNefName(self, aDef=None):
        """Construct the nefName from aDef.name; account for the different possibilities
        """
        if aDef is None:
            return ''

        # all methyls
        if aDef.isMethyl and aDef.isProton:
            _nefName = aDef.name[:-1] + '%'

        # Asn, Gln amine groups
        elif aDef.parent.name in ('ASN', 'GLN') and aDef.name in 'HD21 HD22 HE21 HE22'.split():
            _nefName = aDef.name[:-1] + aDef.name[-1:].replace('1', 'x').replace('2', 'y')

        # Ade, Gua amine groups
        elif aDef.parent.name in ('A', 'DA', 'G', 'DG') and aDef.name in 'H61 H62 H21 H22'.split():
            _nefName = aDef.name[:-1] + aDef.name[-1:].replace('1', 'x').replace('2', 'y')

        # amino acids methylenes
        elif aDef.parent.isAminoAcid and aDef.isMethylene and aDef.isProton:
            _nefName = aDef.name[:-1] + aDef.name[-1:].replace('2', 'x').replace('3', 'y')

        # nucleic acids methylenes
        elif aDef.parent.isNucleicAcid and aDef.isMethylene and aDef.isProton:
            _nefName = aDef.name.replace("''", 'x').replace("'", 'y')

        # Phe, Tyr aromatic sidechains
        elif aDef.parent.name in ('PHE', 'TYR') and aDef.name in 'HD1 CD1 HD2 CD2  HE1 CE1 HE2 CE2'.split():
            _nefName = aDef.name.replace('1', 'x').replace('2', 'y')

        else:
            _nefName = aDef.name

        return _nefName


    def getAtomName(self, residueType, atomName):
        # (try to) get the NTdb definition for this residue, atom
        ntDef = _ntDefs.getDef((residueType, atomName))

class PDBreportReader():
    def __init__(self, reportXML, project):
        self.report = reportXML
        self.xtree = et.parse(self.report)
        self.xroot = self.xtree.getroot()
        self.project = project

    def removeSpaces(self, txt):
        return ','.join(txt.split())

    def _getNefName(self, aDef=None):
        """Construct the nefName from aDef.name; account for the different possibilities
        """
        if aDef is None:
            return ''

        # all methyls
        if aDef.isMethyl and aDef.isProton:
            _nefName = aDef.name[:-1] + '%'

        # Asn, Gln amine groups
        elif aDef.parent.name in ('ASN', 'GLN') and aDef.name in 'HD21 HD22 HE21 HE22'.split():
            _nefName = aDef.name[:-1] + aDef.name[-1:].replace('1', 'x').replace('2', 'y')

        # Ade, Gua amine groups
        elif aDef.parent.name in ('A', 'DA', 'G', 'DG') and aDef.name in 'H61 H62 H21 H22'.split():
            _nefName = aDef.name[:-1] + aDef.name[-1:].replace('1', 'x').replace('2', 'y')

        # amino acids methylenes
        elif aDef.parent.isAminoAcid and aDef.isMethylene and aDef.isProton:
            _nefName = aDef.name[:-1] + aDef.name[-1:].replace('2', 'x').replace('3', 'y')

        # nucleic acids methylenes
        elif aDef.parent.isNucleicAcid and aDef.isMethylene and aDef.isProton:
            _nefName = aDef.name.replace("''", 'x').replace("'", 'y')

        # Phe, Tyr aromatic sidechains
        elif aDef.parent.name in ('PHE', 'TYR') and aDef.name in 'HD1 CD1 HD2 CD2  HE1 CE1 HE2 CE2'.split():
            _nefName = aDef.name.replace('1', 'x').replace('2', 'y')

        else:
            _nefName = aDef.name

        return _nefName

        # Get Nef Names for the atoms

    def getAtomName(self, residueType, atomName):
        # (try to) get the NTdb definition for this residue, atom
        ntDef = _ntDefs.getDef((residueType, atomName))

        # convert atomName to NEF;
        nefAtomName = self._getNefName(ntDef)
        return nefAtomName

    def getRestraintPID(self, pid, restraintSerials, restraintSerial):
        restraintTable = self.project.getByPid(pid)

        rePID = restraintTable.restraints[restraintSerials.index(restraintSerial)].pid
        return rePID

    def getViolationTable(self, structureDataPID) -> pd.DataFrame:
        """Parse the xml xroot into panda's dataFrame
        :return panda's DataFrame
        """
        rows = []
        for LineInTheRoot in self.xroot.iter('violated_distance_restraint'):
            rows.append(LineInTheRoot.attrib)

        if len(rows) == 0:
            # no violated restraints found
            MessageDialog.showWarning('', 'No violated restraints found in file')
            violatedSimplified_dict = {'restraintList': [], 'restraint_id': [], 'model': [], 'violation': []}
            return pd.DataFrame.from_dict(violatedSimplified_dict), pd.DataFrame.from_dict(violatedSimplified_dict)

        viol_restr_table1 = pd.DataFrame(rows)

        # Drop unneeded columns
        columnsToDrop = ['altcode_1', 'altcode_2', 'ent_1', 'ent_2', 'said_1', 'said_2',
                            'icode_1', 'icode_2', 'resnum_1', 'resnum_2']

        viol_restr_table1 = viol_restr_table1.drop(columns=columnsToDrop, axis=1)
        print(viol_restr_table1.head())

        viol_restr_table1['violation'] = pd.to_numeric(viol_restr_table1['violation'], errors='coerce')

        # Get Nef Names for the atoms

        viol_restr_table2 = viol_restr_table1.copy()
        viol_restr_table1['nefName_1'] = viol_restr_table1.apply(lambda row: self.getAtomName(row['resname_1'],
                                                                                              row['atom_1']), axis=1)
        viol_restr_table1['nefName_2'] = viol_restr_table1.apply(lambda row: self.getAtomName(row['resname_2'],
                                                                                              row['atom_2']), axis=1)

        viol_restr_table2['atom_1'] = viol_restr_table2.apply(lambda row: self.getAtomName(row['resname_1'],
                                                                                              row['atom_1']), axis=1)
        viol_restr_table2['atom_2'] = viol_restr_table2.apply(lambda row: self.getAtomName(row['resname_2'],
                                                                                              row['atom_2']), axis=1)


        groupByPDBviolTable = viol_restr_table2.groupby(
            ['rlist_id', 'rest_id', 'resname_1', 'seq_1', 'atom_1',
             'resname_2', 'seq_2', 'atom_2', 'model', 'violation','chain_1','chain_2'], ).count().reset_index()
        print(groupByPDBviolTable.head())

        rtableSerials = [str(r.serial) for r in structureDataPID.restraintTables]

        groupByPDBviolTable["RestraintTable"] = groupByPDBviolTable.apply(lambda row: structureDataPID.restraintTables[rtableSerials.index(row["rlist_id"])].pid, axis = 1)


        rtablePids = [r.pid for r in structureDataPID.restraintTables]

        restraintSerials = []
        for rt in structureDataPID.restraintTables:
            temp = []
            for re in rt.restraints:
                temp.append(str(re.serial))
            restraintSerials.append(temp)



        groupByPDBviolTable['Restraint Pid'] = groupByPDBviolTable.apply(lambda row:
                                                                          self.getRestraintPID(row['RestraintTable'],
                                                                                               restraintSerials[rtablePids.index(row['RestraintTable'])],
                                                                                               row["rest_id"]), axis = 1)

        groupByPDBviolTable['atoms'] = groupByPDBviolTable.apply(lambda row: " - ".join(self.project.getByPid(row['Restraint Pid']).restraintContributions[0].restraintItems[0]), axis = 1)


        columnNameDict = {  'rlist_id':'rlist_id',
                            'rest_id':'restraint_id',
                             'resname_1':'residue_name_1',
                             'seq_1':'sequence_code_1',
                             'atom_1':'atom_name_1',
                             'resname_2':'residue_name_2',
                             'seq_2':'sequence_code_2',
                             'atom_2':'atom_name_2',
                             'model':'model_id',
                             'violation':'violation',
                             'chain_1':'chain_code_1',
                             'chain_2':'chain_code_2' }

        viol_restr_table1 = viol_restr_table1.rename(columns=columnNameDict)
        groupByPDBviolTable=groupByPDBviolTable.rename(columns=columnNameDict)
        print(groupByPDBviolTable.head())
        return viol_restr_table1, groupByPDBviolTable

    def getSimpleViolationTable(self):
        rows = []
        for LineInTheRoot in self.xroot.iter('violated_distance_restraint'):
            rows.append(LineInTheRoot.attrib)

        simple_viol_dict = {'restraintList': [], 'restraint_id': [], 'model': [], 'violation': []}

        if len(rows) == 0:
            # no violated restraints found
            MessageDialog.showWarning('', 'No violated restraints found in file')
            return simple_viol_dict

        pdbViolRestrTable = pd.DataFrame(rows)

        count = 0
        for rsl in pdbViolRestrTable['rlist_id'].unique():
            for eachRestraint in pdbViolRestrTable.loc[(pdbViolRestrTable['rlist_id'] == rsl)]['rest_id']:
                count = count + 1
                # print(rsl, eachRestraint)

                for model in pdbViolRestrTable.loc[(pdbViolRestrTable['rest_id'] == eachRestraint) & (
                        pdbViolRestrTable['rlist_id'] == rsl), 'model'].unique():
                    simple_viol_dict["restraintList"].append(rsl)
                    simple_viol_dict["restraint_id"].append(eachRestraint)
                    simple_viol_dict["model"].append(model)

                    simple_viol_dict["violation"].append(pdbViolRestrTable.loc[
                                                                    (pdbViolRestrTable['rest_id'] == eachRestraint) & (
                                                                            pdbViolRestrTable[
                                                                                'rlist_id'] == rsl) & (
                                                                            pdbViolRestrTable[
                                                                                'model'] == model), 'violation'].iloc[0])

        simple_viol_df = pd.DataFrame.from_dict(simple_viol_dict)

        simple_viol_df['violation'] = pd.to_numeric(simple_viol_df['violation'],
                                                                  errors='coerce')

        return simple_viol_df

    def getRamachandranTable(self) -> pd.DataFrame:
        """Parse the xroot xml tree for Ramachandran violation data
        :return panda's DataFrame
        """
        rows = []
        for LineInTheRoot in self.xroot.iter('ModelledSubgroup'):
            rows.append(LineInTheRoot.attrib)

        ramachandranTable = pd.DataFrame(rows)

        # I do not need those columns at the moment:
        #             columnsToDropOff = ['altcode', 'chain', 'ent', 'said','icode', ]
        #             ramachandranTable = ramachandranTable.drop(columns=columnsToDropOff, axis=1)

        ramachandranTable['resnum'] = pd.to_numeric(ramachandranTable['resnum'], downcast="integer",
                                                    errors='coerce')
        ramachandranTable['phi'] = pd.to_numeric(ramachandranTable['phi'], errors='coerce')
        ramachandranTable['psi'] = pd.to_numeric(ramachandranTable['psi'], errors='coerce')

        return ramachandranTable


    def getSimpleRamachandranTable(self) -> pd.DataFrame:
        """Parse the xroot xml tree for Ramachandran violation data; create simplified version
        :return panda's DataFrame
        """
        rows = []
        ramaSimplified_dict = {'resnum': [], 'resname': [], 'favored': [], 'allowed': [], 'outlier': []}
        for LineInTheRoot in self.xroot.iter('ModelledSubgroup'):
            rows.append(LineInTheRoot.attrib)

        ramachandranTable = self.getRamachandranTable()

        for residue in ramachandranTable['resnum'].unique():
            ramaSimplified_dict["resnum"].append(residue)
            ramaSimplified_dict["resname"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue)]['resname'].iloc[0])
            ramaSimplified_dict["favored"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue) & (
                    ramachandranTable['rama'] == 'Favored')]['model'].count())
            ramaSimplified_dict["allowed"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue) & (
                    ramachandranTable['rama'] == 'Allowed')]['model'].count())
            ramaSimplified_dict["outlier"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue) & (
                    ramachandranTable['rama'] == 'OUTLIER')]['model'].count())

        ramaSimplified_DataFrame = pd.DataFrame.from_dict(ramaSimplified_dict)

        return ramaSimplified_DataFrame

    def getSimpleRotamericTable(self) -> pd.DataFrame:
        """Parse the xroot xml tree for side chain violation data; create simplified version
        :return panda's DataFrame
        """
        rows = []
        ramaSimplified_dict = {'resnum': [], 'resname': [], 'favored': [], 'allowed': [], 'outlier': []}
        for LineInTheRoot in self.xroot.iter('ModelledSubgroup'):
            rows.append(LineInTheRoot.attrib)

        ramachandranTable = self.getRamachandranTable()

        for residue in ramachandranTable['resnum'].unique():
            ramaSimplified_dict["resnum"].append(residue)
            ramaSimplified_dict["resname"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue)]['resname'].iloc[0])
            ramaSimplified_dict["favored"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue) & (
                    ramachandranTable['rota'] == 'Favored')]['model'].count())
            ramaSimplified_dict["allowed"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue) & (
                    ramachandranTable['rota'] == 'Allowed')]['model'].count())
            ramaSimplified_dict["outlier"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue) & (
                    ramachandranTable['rota'] == 'OUTLIER')]['model'].count())

        ramaSimplified_DataFrame = pd.DataFrame.from_dict(ramaSimplified_dict)

        return ramaSimplified_DataFrame


    def getSimpleRotamericTable(self) -> pd.DataFrame:
        """Parse the xroot xml tree for side chain violation data; create simplified version
        :return panda's DataFrame
        """
        rows = []
        ramaSimplified_dict = {'resnum': [], 'resname': [], 'favored': [], 'allowed': [], 'outlier': []}
        for LineInTheRoot in self.xroot.iter('ModelledSubgroup'):
            rows.append(LineInTheRoot.attrib)

        ramachandranTable = self.getRamachandranTable()

        for residue in ramachandranTable['resnum'].unique():
            ramaSimplified_dict["resnum"].append(residue)
            ramaSimplified_dict["resname"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue)]['resname'].iloc[0])
            ramaSimplified_dict["favored"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue) & (
                    ramachandranTable['rota'] == 'Favored')]['model'].count())
            ramaSimplified_dict["allowed"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue) & (
                    ramachandranTable['rota'] == 'Allowed')]['model'].count())
            ramaSimplified_dict["outlier"].append(ramachandranTable.loc[(ramachandranTable['resnum'] == residue) & (
                    ramachandranTable['rota'] == 'OUTLIER')]['model'].count())

        ramaSimplified_DataFrame = pd.DataFrame.from_dict(ramaSimplified_dict)

        return ramaSimplified_DataFrame



class ImportWWPDBdataPopup(CcpnDialogMainWidget):
    """

    """
    FIXEDWIDTH = True
    FIXEDHEIGHT = False

    _GREY = '#888888'

    title = 'Import wwPDB data (Alpha)'

    def __init__(self, parent=None, mainWindow=None, title=title, xmlPath=None, **kwds):
        """
        :param parent: parent window
        :param mainWindow: MainWindow instance
        :param title: title for the popup
        :param xmlPath: initial path to xml-file (guessed from project if None)
        :param kwds: options keyword arguments (GWV: which?)
        """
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

        self._xmlPath = xmlPath

        self._createWidgets()

        # enable the buttons
        # self.tipText = ''
        # self.setOkButton(callback=self._okCallback, tipText =self.tipText, text='Import data', enabled=True)
        self.setUserButton(text='Import data', tipText='Import data from xml-file into project',
                           callback=self._importData)

        self.setCloseButton(callback=self.reject, tipText='Close')
        self.setDefaultButton(CcpnDialogMainWidget.CLOSEBUTTON)

        # initialise the buttons and dialog size
        self._postInit()
        # self._okButton = self.dialogButtons.button(self.OKBUTTON)

    @property
    def _hasStructureData(self) -> bool:
        """:return True if project has StructureData
        """
        return len(self.project.structureData) > 0

    def _createWidgets(self):

        _height = 30
        _col1 = 0
        _col2 = 3

        row = -1

        row += 1
        pathFrame = Frame(parent=self.mainWidget, setLayout=True, grid=(0, 0), gridSpan=(1, 5))
        self.pathLabel = Label(pathFrame, text="Path to wwPDB XML report", grid=(row, 0), hAlign='left')
        self.pathData = PathEdit(pathFrame, grid=(0, 1), gridSpan=(1, 1), vAlign='t',
                                 withSuffix='.xml', callback=self._updateCallback)
        self.pathData.setMinimumWidth(400)
        self.pathDataButton = Button(pathFrame, grid=(0, 2), callback=self._getPathFromDialog,
                                     icon='icons/directory', hPolicy='fixed')

        row += 1
        LabeledHLine(self.mainWidget, text='XML report', grid=(row, 0), gridSpan=(1, 2),
                     style='SolidLine', colour=self._GREY, sides='both')

        LabeledHLine(self.mainWidget, text='Project Destinations', grid=(row, _col2), gridSpan=(1, 2),
                     style='SolidLine', colour=self._GREY, sides='both')

        row += 1

        self.pathLabel = Label(self.mainWidget, text="StructureData", grid=(row, _col2), hAlign='right')
        self.structureDataWidget = StructureDataPulldown(
            parent=self.mainWidget,
            mainWindow=self.mainWindow,
            labelText='',  # effectively removes the label
            default=None,
            grid=(row, _col2 + 1), gridSpan=(1, 1), minimumWidths=(0, 400),
            showSelectName=True,
            sizeAdjustPolicy=QtWidgets.QComboBox.AdjustToContents,
            callback=self._updateCallback
        )

        row += 1
        self.checkLabel = Label(self.mainWidget, text="Import violated Restraints", grid=(row, 0), hAlign='right')
        self.checkBox = CheckBox.CheckBox(self.mainWidget, grid=(row, 1), checked=True,
                                          callback=self._updateCallback)
        Label(self.mainWidget, text="---> ViolationTable", grid=(row, _col2), hAlign='right')
        self.violName = LineEdit.LineEdit(self.mainWidget, text='wwPDB_violated', grid=(row, _col2 + 1),
                                          textAlignment='left', editable=self._hasStructureData)
        self.violName.setMinimumWidth(100)

        row += 1
        self.checkLabel1 = Label(self.mainWidget, text="Import Ramachandran", grid=(row, 0), hAlign='right')
        self.checkBox1 = CheckBox.CheckBox(self.mainWidget, grid=(row, 1), checked=True,
                                           callback=self._updateCallback)
        Label(self.mainWidget, text="---> DataTable", grid=(row, _col2), hAlign='right')
        self.ramaName = LineEdit.LineEdit(self.mainWidget, text='wwPDB_Ramachandran', grid=(row, _col2 + 1),
                                          textAlignment='left', editable=self._hasStructureData)
        self.ramaName.setMinimumWidth(100)

        row += 1
        self.checkLabel2 = Label(self.mainWidget, text="Import Rotameric Data", grid=(row, 0), hAlign='right')
        self.checkBox2 = CheckBox.CheckBox(self.mainWidget, grid=(row, 1), checked=True,
                                           callback=self._updateCallback)
        Label(self.mainWidget, text="---> DataTable", grid=(row, _col2), hAlign='right')
        self.rotaName = LineEdit.LineEdit(self.mainWidget, text='wwPDB_Rotameric', grid=(row, _col2 + 1),
                                          textAlignment='left', editable=self._hasStructureData)
        self.rotaName.setMinimumWidth(100)

        # row += 1
        # self.importButton = Button(self.mainWidget, grid=(row, _col2), gridSpan=(1,2),
        #                             text='Import data', callback=self._importData,
        #                             hPolicy='expanding')
        # self.importButton.setFixedHeight(_height)

        if self._xmlPath is not None:
            self.pathData.setText(self._xmlPath)
        else:
            # Try to set a sensible initial path
            _path = self.project.application.dataPath
            _runs = [str(p) for p in _path.glob('*/*/*.xml') if p.is_file()]
            if len(_runs) > 0:
                self.pathData.setText(str(_runs[0]))

        self._updateCallback()

    def _getPathFromDialog(self):

        _currentPath = self.pathData.get()
        if len(_currentPath) > 0:
            _directory = aPath(_currentPath).parent.asString()
        else:
            _directory = self.project.application.dataPath.asString()

        dialog = OtherFileDialog(parent=self.mainWindow, _useDirectoryOnly=False, directory=_directory)
        dialog._show()
        if (path := dialog.selectedFile()) is not None:
            self.pathData.setText(str(path))

    def _updateCallback(self, callbackDict={}):
        """Check if the entry boxes should be enabled
        """
        _hasPath = self.pathData.isValid
        _hasSelection = (self.structureDataWidget.getSelectedObject() is not None)
        self.ramaName.setEnabled(_hasPath and self.checkBox1.get() and _hasSelection)
        self.violName.setEnabled(_hasPath and self.checkBox.get() and _hasSelection)
        self.rotaName.setEnabled(_hasPath and self.checkBox2.get() and _hasSelection)

    def _importData(self):

        if self.project:
            xml_file = self.pathData.get()
            if not xml_file:  # returned an empty string
                MessageDialog.showWarning('', 'Set the path to wwPDB XML report')
                return

            if (structureData := self.structureDataWidget.getSelectedObject()) is None:
                MessageDialog.showWarning('', 'Select a StructureData instance first')
                return

            # run the calculation
            # print('Running with File: %s' %(xml_file))
            with undoBlockWithoutSideBar():
                with notificationEchoBlocking():

                    pdbReport = PDBreportReader(xml_file, self.project)

                    if self.checkBox.isChecked():
                        _dataA, _grpDataA = pdbReport.getViolationTable(structureData)

                        unique_rest_ids = sorted(_dataA['rlist_id'].unique().tolist())

                        for uniqueRestID in unique_rest_ids:
                            filtered_df = _dataA[_dataA['rlist_id'] == uniqueRestID]
                            dfName = self.violName.text() + '_restraintList' + str(uniqueRestID)
                            structureData.newViolationTable(name=dfName, data=filtered_df,
                                                            comment='violated restraints from PDB')

                        # Grouped table generator
                        for uniqueRestID in unique_rest_ids:
                            filtered_df = _grpDataA[_grpDataA['rlist_id'] == uniqueRestID]
                            dfName = self.violName.text() + '_restraintList' + str(uniqueRestID)
                            structureData.newViolationTable(name=dfName+'_Grouped', data=filtered_df,
                                                        comment='Group violated restraints from PDB')

                    if self.checkBox1.isChecked():
                        _data1 = pdbReport.getRamachandranTable()
                        _data2 = pdbReport.getSimpleRamachandranTable()

                        self.project.newDataTable(name=self.ramaName.text(), data=_data1, comment='ramachandran data from PDB')
                        self.project.newDataTable(name=self.ramaName.text()+'_short', data=_data2, comment='Simplified Ramachandran Data')


                    if self.checkBox2.isChecked():
                        _data3 = pdbReport.getSimpleRotamericTable()
                        self.project.newDataTable(name=self.rotaName.text() + '_short', data=_data3,
                                                  comment='Simplified Rotameric Data')
                    MessageDialog.showInfo(self.title, f'Completed importing {xml_file}')

            self.accept()


if __name__ == '__main__':

    popup = ImportPDBdataPopup(mainWindow=mainWindow)
    popup.show()
    popup.raise_()
