"""
Module Documentation here
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2019"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$Date: 2021-04-26 12:13:48 +0100 (Mon, April 26, 2021) $"
__version__ = "$Revision: 3.0.1 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2021-04-26 12:13:48 +0100 (Mon, April 26, 2021) $"
#=========================================================================================
# Start of code
#=========================================================================================

import os
import subprocess
from ccpn.ui.gui.modules.PyMolUtil import _chemicalShiftMappingPymolTemplate
from ccpn.ui.gui.widgets import MessageDialog
from ccpn.util.Colour import hexToRgb
from ccpn.util.Logging import getLogger


Test_PDB_Path = pdbPath = '/Users/luca/Desktop/restraint/pymol/fold_20selected.pdb'

def getRestraintAtomsPair(restraint):
    """ Get the first pair of atoms from a restraint"""
    if len(restraint.restraintContributions) > 0:
        if restraint.restraintContributions[0].restraintItems:
            return [restraint.project.getAtom(x) for x in restraint.restraintContributions[0].restraintItems[0]]
    return []

def _restraintPymolTemplate(filePath, pdbPath, selection):

    """
    _CCPNnmr Internal. Used in RestraintTable  Module.
    This creates a file with a PyMol script to mirror selections etc..."""

    if os.path.exists(pdbPath):
        warn = 'This script is auto-generated. Any changes here will be lost.'
        with open(filePath, 'w') as f:
            # general setup
            f.write('''\n"""''' + warn + '''"""''')
            f.write('''\nfrom pymol import cmd''')
            f.write('''\n''')
            f.write('''\ncmd.load("''' + pdbPath + '''") ''')
            f.write('''\ncmd.util.cbam''')
            f.write('''\ncmd.util.ss''')
            f.write('''\ncmd.show('cartoon')''')
            f.write('''\ncmd.hide('lines')''')
            # seletion

    return filePath


def pymolAPImacro(pdbPath):
    from pymol import cmd
    cmd.reinitialize
    cmd.load(pdbPath)
    cmd.hide('lines')
    cmd.show('cartoon')
    cmd.util.cbam
    cmd.util.ss
    # cmd.alter(ss='l')




def _showOnMolecularViewer(application, pdbPath, scriptPath):
    """
    run pymol with a pdb file and execute the ccpn script
    """

    mainWindow = application.mainWindow
    pymolAppPath = application.preferences.externalPrograms.pymol

    if not os.path.exists(pymolAppPath):
        ok = MessageDialog.showOkCancelWarning('Molecular Viewer not Set'
                                               , 'Select the executable file on preferences')
        if ok:
            from ccpn.ui.gui.popups.PreferencesPopup import PreferencesPopup

            pp = PreferencesPopup(parent=mainWindow, mainWindow=mainWindow,
                                  preferences=application.preferences)
            pp.tabWidget.setCurrentIndex(pp.tabWidget.count() - 1)
            pp.exec_()
            return

    try:
        pymolProcess = subprocess.Popen(pymolAppPath + ' -r ' + scriptPath,
                                             shell=True,
                                             stdout=subprocess.PIPE,
                                             stderr=subprocess.PIPE)
    except Exception as e:
        getLogger().warning('Pymol not started. Check executable.', e)
