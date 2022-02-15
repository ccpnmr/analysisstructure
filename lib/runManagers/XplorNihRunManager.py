"""
A class for managing xplor_nih Structure calculation Run's

IN_PROGRESS
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2022"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license",
               )
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y"
                 )
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2022-02-15 15:12:30 +0000 (Tue, February 15, 2022) $"
__version__ = "$Revision: 3.1.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: geertenv $"
__date__ = "$Date: 2020-02-10 10:28:41 +0000 (Thu, February 10, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================

import sys

from ccpn.util.traits.CcpNmrJson import Constants, update, CcpNmrJson
from ccpn.util.traits.CcpNmrTraits import \
    Unicode, Dict, List, V3ObjectList, V3Object, Bool, CPath, Int
from ccpn.util.Logging import getLogger
from ccpn.util.Path import aPath, Path

from ccpn.AnalysisStructure.lib.runManagers.RunManagerABC import RunManagerABC
from ccpn.framework.Preferences import getPreferences, \
    XPLOR_NIH_PATH, TALOS_PATH, CYANA_PATH, ARIA_PATH


class XplorNihRunManager(RunManagerABC):
    """
    Class that maintains xplor_nih structure calculation functionality
    """
    _RUN_TYPE = 'xplor_nih'

    # xplor_nih-specific

    # cleaning up and violation analysis
    nefViolationPath = CPath(allow_none=True, default_value=None).tag(
                                            info='The (relative) path of the violation file in Nef format'
    )

    cleanupDone = Bool(default_value=False).tag(info='flag to indicate if cleanup has been done'
    )

    # program-defs; don't save these to json
    _xplorPath = CPath(allow_none=True, default_value=None).tag(
                                     info='The path of the xplor_nih executable; typically set from preferences',
                                     saveToJson=False
     )

    _talosnPath = CPath(allow_none=True, default_value=None).tag(
                                      info='The path of the talosn executable; typically set from preferences',
                                      saveToJson=False
     )


    def __init__(self, project):
        """
        :param project: the project instance
        """
        super().__init__(project=project)

        #xplor_nih specific
        if (_path := getPreferences().get(XPLOR_NIH_PATH)) is not None:

            _path = aPath(_path)
            self._xplorPath = _path

            if not self._xplorPath.exists():
                getLogger().warning('xplor_nih executable not found at "%s"' % self._xplorPath)

            if self._xplorPath.exists() and not self._xplorFilesDirectory.exists():
                getLogger().warning('xplor_nih Nef files directory not found at "%s"' % self._xplorFilesDirectory)


        # Path for TalosN executable (depending where the calculation is run).
        if (_path := getPreferences().get(TALOS_PATH)) is not None:

            _path = aPath(_path)
            self._talosnPath = _path

            if not self._talosnPath.exists():
                getLogger().warning('TalosN executable not found at "%s"' % self._talosnPath)

    @property
    def _xplorRootDirectory(self):
        """:return the xplor root directory; or None if self._xplorPath is undefined
        """
        if self._xplorPath is None:
            return None
        else:
            return self._xplorPath.parent.parent

    @property
    def _xplorFilesDirectory(self):
        """:return the xplorNef files directory; or None if self._xplorPath is undefined
        """
        if self._xplorPath is None:
            return None
        else:
            return self._xplorRootDirectory /  'eginput' / 'pasd' / 'nef'

    #-------------------------------------------------------------------------------

    def setupCalculation(self):
        """This sets up the xplor_nih calculation
        """
        if self._xplorPath is None:
            raise RuntimeError('Undefined xplor_nih path')

        # Create a new directory with a time stamp
        self.fetchDirectory(useTimeStamp=True)

        # step 1; create the Nef input file
        _nefInputPath = self.writeNefInputFile()

        # step 2; copy files from xplor_nih directory to the working  directory
        if self._xplorFilesDirectory.exists():
            copy_tree(self._xplorFilesDirectory.asString(), self.runPath.asString())
        else:
            getLogger().warning('Directory "%s" does not exists, cannot copy template files' % self._xplorFilesDirectory)

        # # step 3
        # _script = self._writeXplorScript()

        #
        # # step 4
        # editTalosSH(self.runPath)

        self.setupDone = True


    def cleanup(self):
        """Cleans up the resulting Xplor-generated files into a directory structure
        """
        if not self.setupDone:
            raise RuntimeError('Setup was not done')
        if self.cleanupDone:
            raise RuntimeError('Cleanup was already done')

        # do whatever is needed

        self.cleanupDone = True

    def _writeXplorScript(self, scriptPath=None) -> Path:
        """use the README file to convert to a xplor-script
        :param scriptPath: optional relative path name for script
        :return The abolute path to script as a Path instance
        """

        if scriptPath is not None:
            # optionally define a non-default relative path of the script; i.e. just the filename
            self.scriptPath = scriptPath

        _readme = self.runPath / 'README'
        if not _readme.exists():
            raise RuntimeError('File "%s" does not exist' % _readme)
        with _readme.open(mode='r') as fp:
            lines = fp.readlines()

        _spectrumNames = [pl.spectrum.name for pl in self.peakLists]
        _spectrumNamesString = '  '.join(_spectrumNames)

        _scriptPath = self.runPath / self.scriptPath

        with _scriptPath.open(mode='w') as fp:

            fp.write("alias xplor = '%s'\n" % self._xplorPath)
            fp.write("alias talosn = '%s'\n" % self._talosnPath)

            # Now process all the lines of the script
            for line in lines:

                if "name=CCPN_H1GI_clean" in line:
                    line = line.replace('CCPN_H1GI_clean', self.project.name)

                elif 'CNOESY-173`3` 3dNOESY-182`3`' in line:
                    line = line.replace('CNOESY-173`3` 3dNOESY-182`3`', _spectrumNamesString)

                fp.write(line)

        return _scriptPath

XplorNihRunManager.register()



_xplorScript = f"""
#!/bin/sh

# An example of performing a PASD calculation from  NEF-formatted input
#

# This is an executable script for bash, dash or Bourne-shell compatible
# shells. The full procedure can be run using the command
#  sh README
#  

#    Procedure

#
#  specify the prefix of the input NEF filename (portion without .nef)

  name={self.nefInputPath}

# 
# 1) Generate Talos-N torsion angle restraints from chemical shifts.

  ./runTalos.sh {self.nefInputPath}.nef

# This generates {self.nefInputPath}_new.nef, which should be used for the 
# the PASD structure calculation.
#

 
#
# 2) a snippet to list spectra in the NEF file:

pyXplor <<EOF
from nefTools import *
nef = readNEF('{self.nefInputPath}.nef') 
print("%25s %6s"%("Spectrum Name","Num Peaks"))
for n in getBlockNames(nef,'spectrum'):
    print("%25s %6d" %(n,len(getBlock(nef,'spectrum',n).nef_peak.index)))
EOF

#
#  Choose spectrum names to use

  spectra='{spectrumNamesString}'

# 
# 3) Run initMatch3d. The second argument given to the initMatch scripts is the
# name of the spectrum in the NEF file.

for spectrum in $spectra; do xplor initMatch3d.py ${name}.nef $spectrum; done

# initMatch3d.py should work for 3D spectra. It does not yet support 2D or
# 4D spectra- making this change is not difficult.

#
# 4) Run jointFilter - generate initial assignment likelihoods based on
# possible assignment connectivities.

xplor jointFilter.py ${name}.nef $spectra

# this generates *_pass2.peaks and *_pass2.shiftAssignments

#
# 5) First pass of structure calculation. Initially, assignment likelihoods
# are the jointFilter connectivity-based values. During the structure
# calculation these values are gradually switched over to being based solely
# on structure-based values.

  xplor -parallel pass2.py ${name}_new.nef $spectra

# 
# 6) update assignment likelihoods based on the 50 lowest energy structures
# from the previous calculation.

  xplor summarize_pass2.py ${name}_new.nef $spectra

# this generates *_pass3.peaks and *_pass3.shiftAssignments


# 
# 7) Second pass of structure calculation

  xplor -parallel pass3.py ${name}_new.nef $spectra

# 
# 8) generate final assignment likelihoods based on the 50 lowest energy 
# pass3 structures.

  xplor summarize_pass3.py ${name}_new.nef $spectra

# 
# 9) write out a new NEF file using distance restraints from the PASD
# calculation and TalosN dihedral restraints.

  xplor makeNEF.py ${name}_new.nef $spectra

# this creates the file out.nef, containing distance restraints from the
# PASD calculation in addition to the Talos-N dihedral restraints.

# 
# 10) run structure calculation using the NEF restraints.

  xplor -parallel fold.py -nef out.nef

# the results from the lowest energy 20 (of 100 total) structures is
# summarized in fold_##.sa.stats

# When run, the script validateFold.sh validates that the number of long-range
# assignments determined by PASD is sufficient, and that the precision of
# the structures calculated by fold.py is an acceptable (small) value.
"""
