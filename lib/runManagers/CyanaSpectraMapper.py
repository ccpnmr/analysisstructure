"""
Cyana Spectra Mapper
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
__dateModified__ = "$dateModified: 2024-12-03 10:44:01 +0000 (Tue, December 03, 2024) $"
__version__ = "$Revision: 3.2.11 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Geerten Vuister $"
__date__ = "$Date: 2022-03-09 16:04:57 +0000 (Thu, March 9, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================

from ccpn.util.Logging import getLogger
from ccpn.util.Path import aPath, Path

from ccpn.ui.gui.widgets.MessageDialog import showWarning
import os


class CyanaSpectraMapper:
    """
    Class that maintains CCPN to Cyana spectra dimension mapping
    """

    """
    Dictionary to map CCPN spectra info to CYANA spectra info
    """
    # noinspection PyDictCreation
    # allNucleiDifferent indicates that there is only swap to do for Cyana axis codes (15N == N)
    # dimensions gives an atom key that translates to the cyana atom name.

    spectraMapping = {
        'HNCA': {'cyanaName' : 'HNCA', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        '13C HSQC/HMQC': {'cyanaName' : 'C13HSQC', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        '15N HSQC/HMQC': {'cyanaName' : 'N15HSQC', 'atoms': ['N', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                          'dimensions': {'N': 'N', 'H': 'H'}},
        'HNcoCA': {'cyanaName' : 'HNcoCA', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                   'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HNCA/CB': {'cyanaName' : 'CBCANH', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                   'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'CB/CAcoNH': {'cyanaName'         : 'CBCAcoNH', 'atoms': ['HN', 'N', 'C'], 'type': '3D',
                      'allNucleiDifferent': True, 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HNcoCA/CB': {'cyanaName'         : 'CBCAcoNH', 'atoms': ['HN', 'N', 'C'], 'type': '3D',
                      'allNucleiDifferent': True, 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HNCO': {'cyanaName' : 'HNCO', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'hCcacoNH-TOCSY': {'cyanaName' : 'CcoNH', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                  'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        }

    spectraMapping['13C HSQC-NOESY'] = {"cyanaName": "C13NOESY", "type":"3D-noesy",'allNucleiDifferent': False,
                                        "dimensions":{'throughSpace':'H', 'oneBond':'HC', 'hetero':'C'}}
    spectraMapping['15N HSQC-NOESY'] = {"cyanaName": "N15NOESY", "type":"3D-noesy",'allNucleiDifferent': False,
                                        "dimensions":{'throughSpace':'H', 'oneBond':'HN', 'hetero':'N'}}

    spectraMapping['15N NOESY-HSQC'] = {"cyanaName": "N15NOESY", "type":"3D-noesy",'allNucleiDifferent': False,
                                        "dimensions":{'throughSpace':'H', 'oneBond':'HN', 'hetero':'N'}}

    spectraMapping['NOESY'] = {"cyanaName" : "NOESY", "type": "2D",'allNucleiDifferent': False,
                                       "dimensions": {'from': 'H1', 'to': 'H2'}}

    spectraMapping['15N HSQC-TOCSY'] = {"cyanaName": "N15TOCSY", "type":"3D-tocsy",'allNucleiDifferent': False,
                                        "dimensions":{'relayed':'H', 'oneBond':'HN', 'hetero':'N'}}

    spectraMapping['15N TOCSY-HSQC'] = {"cyanaName": "N15TOCSY", "type":"3D-tocsy",'allNucleiDifferent': False,
                                        "dimensions":{'relayed':'H', 'oneBond':'HN', 'hetero':'N'}}


    spectraMapping['ARGGHHH'] = {"cyanaName": "ARGGHHH", "type":"new-type",'allNucleiDifferent': False,
                                        "dimensions":{'hetero':'N', 'notIndirect':'HN', 'Indirect':'H'}}



        # # following are Cyana names and have not yet been updated to CCPN
        # # keys should be ccpn spectra names.
        #
        # 'C13HSQCPOS'     : {'cyanaName' : 'C13HSQCPOS', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'C': 'C', 'H': 'H'}},
        # 'C13HSQCNEG'     : {'cyanaName' : 'C13HSQCNEG', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'C': 'C', 'H': 'H'}},
        #
        # 'N15NOESYC13HSQC': {'cyanaName'         : 'N15NOESYC13HSQC', 'atoms': ['C', 'HN', 'N'], 'type': '3D-noesy',
        #                     'allNucleiDifferent': True, 'dimensions': {'C': 'C', 'H': 'HN', 'N': 'N'}},
        # 'C13NOESYN15HSQC': {'cyanaName'         : 'C13NOESYN15HSQC', 'atoms': ['N', 'HC', 'C'], 'type': '3D-noesy',
        #                     'allNucleiDifferent': True, 'dimensions': {'N': 'N', 'H': 'HC', 'C': 'C'}},
        #
        # 'iHNCA'          : {'cyanaName' : 'iHNCA', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
        #                     'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        #  'HNcaCO'         : {'cyanaName' : 'HNcaCO', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
        #                     'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        # 'HCAcoN'         : {'cyanaName' : 'HCAcoN', 'atoms': ['HC', 'C', 'N'], 'type': '3D', 'allNucleiDifferent': True,
        #                     'dimensions': {'H': 'HC', 'C': 'C', 'N': 'N'}},
        #
        # 'CBCANHPOS'      : {'cyanaName'         : 'CBCANHPOS', 'atoms': ['HN', 'N', 'C'], 'type': '3D',
        #                     'allNucleiDifferent': True, 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        # 'CBCANHNEG'      : {'cyanaName'         : 'CBCANHNEG', 'atoms': ['HN', 'N', 'C'], 'type': '3D',
        #                     'allNucleiDifferent': True, 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        # 'iCBCANH'        : {'cyanaName'         : 'iCBCANH', 'atoms': ['HN', 'N', 'C'], 'type': '3D',
        #                     'allNucleiDifferent': True, 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        #
        # 'CBHaro'         : {'cyanaName' : 'CBHaro', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'C': 'C', 'H': 'H'}},
        # 'CBHDaro'        : {'cyanaName' : 'CBHDaro', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'C': 'C', 'H': 'H'}},
        # 'CBHEaro'        : {'cyanaName' : 'CBHEaro', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'C': 'C', 'H': 'H'}},
        # 'NcaCX'          : {'cyanaName' : 'NcaCX', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'N': 'N', 'C': 'C'}},
        # 'NcoCX'          : {'cyanaName' : 'NcoCX', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'N': 'N', 'C': 'C'}},
        # 'NCO'            : {'cyanaName' : 'NCO', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'N': 'N', 'C': 'C'}},
        # 'NCA'            : {'cyanaName' : 'NCA', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'N': 'N', 'C': 'C'}},
        # 'PAIN'           : {'cyanaName' : 'PAIN', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'N': 'N', 'C': 'C'}},
        # 'coNCA'          : {'cyanaName' : 'coNCA', 'atoms': ['N', 'CA'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'N': 'N', 'C': 'CA'}},
        # 'caNCO'          : {'cyanaName' : 'caNCO', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
        #                     'dimensions': {'N': 'N', 'C': 'C'}},
        # }


    def __init__(self, project, spectra):

        self.project = project
        self.ccpnSpectra = spectra
        self.cyanaSpectra = None

        # Use translation dictionary to get the cyananame for the spectra
        self.cyanaName = self.spectraMapping[self.ccpnSpectra.synonym]["cyanaName"]
        print(f'Processing {self.ccpnSpectra.synonym}')
        print(self.spectraMapping[self.ccpnSpectra.synonym])
        if self.spectraMapping[self.ccpnSpectra.synonym]['allNucleiDifferent'] == True:
            # we go through this so that we can set the cyanaSpectra Type to allNucleiDifferent
            # rather than the original type which is something like  "3d"
            self.cyanaSpectra = {"cyanaName" : self.cyanaName,
                                 "type": "allNucleiDifferent",
                                 "dimensions": self.spectraMapping[self.ccpnSpectra.synonym]['dimensions']}
        else:
            # If though the type isn't allNucleiDiff then we just pull in the
            # original data from spectraMapping.
            self.cyanaSpectra = self.spectraMapping[self.ccpnSpectra.synonym]

        if self.cyanaSpectra == None :
            showWarning('Experiment Setup error',
                        'cyanaSpectra is None - probable error because the experiment type of this spectra is not configured in the macro.')

    def exportSpectraNEFccpn(self, pathOut):
        pathOut = os.path.join(pathOut, self.ccpnSpectra.name)
        pidList = [self.ccpnSpectra.pid]
        self.project.exportNef(path=pathOut,
                               overwriteExisting=True,
                               skipPrefixes=['ccpn'],
                               expandSelection=False,
                               pidList=pidList)
        return


    def mapAxis(self):
        print("mapping axis...")
        # Aim of this function is for each axis determine the correct dimensionTriple
        # from the ccpnSpectra. The cyanaSpectra 'type' tells us how to work with the
        # dimensions. This requires looking at the magnetisation transfer for spectra
        # 'types' which contain multiple versions of the same nuclei eg H, HN , H1, H2

        self.cyanaSpectra["dimensionTriples"] = {}

        print(self.cyanaSpectra["type"])
        # This section is straightforward as all nuclei are unique for this atom type.
        if self.cyanaSpectra["type"] == "allNucleiDifferent":
            # uses the allNucleiDifferent mapping available because the nuclei are unique
            self.cyanaSpectra['dimensionTriples'] = {}
            print(self.cyanaSpectra['dimensions'])
            for key, value in self.cyanaSpectra['dimensions'].items():
                #go through each spectra dimension and check if it matches the expected
                print(key, value)
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    print(dimTriple[1][0], key[0], dimTriple, dimTriple[1][0] == key[0])
                    # is first letter of the isotope in the dimension triple (eg (1,H2,2) )the same
                    # as the key , if so then set the triple equal to this axis
                    if dimTriple[1][0] == key[0]:
                        self.cyanaSpectra['dimensionTriples'][key] = dimTriple
                        print(self.cyanaSpectra['dimensionTriples'][key])
                        break
            return

        if self.cyanaSpectra["type"] == "3D-noesy":

            #step 1 identify nonHatom
            hetIsotope = self.cyanaSpectra['dimensions']['hetero'][0]
            posDimensions = []

            # Triples look like (1,H,2)

            for dimTriple in self.ccpnSpectra.dimensionTriples:
                if dimTriple[1][0] == hetIsotope:
                    posDimensions.append(dimTriple)

            if len(posDimensions) == 1:
                heteroAtomTriple = posDimensions[0]
            else:
                print("... something wrong!!")
                print(hetIsotope, self.cyanaSpectra['dimensions'])

            # step 2 identify connected proton
            for mag in self.ccpnSpectra.magnetisationTransfers:
                if (mag[2] != 'onebond'): continue
                if (mag[0] == heteroAtomTriple[2]): connected = mag[1]
                if (mag[1] == heteroAtomTriple[2]): connected = mag[0]
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    if dimTriple[2] == connected:
                        connectedAtomTriple = dimTriple

            # step 3 identify through space nuclei
            for mag in self.ccpnSpectra.magnetisationTransfers:
                if (mag[2] != 'through-space'): continue
                if (mag[0] == connectedAtomTriple[2]): thru = mag[1]
                if (mag[1] == connectedAtomTriple[2]): thru = mag[0]
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    if dimTriple[2] == thru:
                        thruAtomTriple = dimTriple

            self.cyanaSpectra['dimensionTriples'] = {}
            self.cyanaSpectra['dimensionTriples']['hetero'] = heteroAtomTriple
            self.cyanaSpectra['dimensionTriples']['oneBond'] = connectedAtomTriple
            self.cyanaSpectra['dimensionTriples']['throughSpace'] = thruAtomTriple

            return

        if self.cyanaSpectra["type"] == "3D-tocsy":

            #step 1 identify nonHatom
            hetIsotope = self.cyanaSpectra['dimensions']['hetero'][0]
            posDimensions = []

            # go through dimension triples and get triple for the hetero
            for dimTriple in self.ccpnSpectra.dimensionTriples:
                if dimTriple[1][0] == hetIsotope:
                    posDimensions.append(dimTriple)

            print(posDimensions)
            #hopefully posDimensions only contains 1 dimension
            if len(posDimensions) == 1:
                heteroAtomTriple = posDimensions[0]
            else:
                print("... something wrong!!")
                print(hetIsotope, self.cyanaSpectra['dimensions'])

            # step 2 identify connected proton
            for mag in self.ccpnSpectra.magnetisationTransfers:
                if (mag[2] != 'onebond'): continue
                if (mag[0] == heteroAtomTriple[2]): connected = mag[1]
                if (mag[1] == heteroAtomTriple[2]): connected = mag[0]
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    if dimTriple[2] == connected:
                        connectedAtomTriple = dimTriple

            # step 3 identify through space nuclei
            for mag in self.ccpnSpectra.magnetisationTransfers:
                if (mag[2] != 'relayed'): continue
                if (mag[0] == connectedAtomTriple[2]): thru = mag[1]
                if (mag[1] == connectedAtomTriple[2]): thru = mag[0]
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    if dimTriple[2] == thru:
                        relayAtomTriple = dimTriple

            self.cyanaSpectra['dimensionTriples'] = {}
            self.cyanaSpectra['dimensionTriples']['hetero'] = heteroAtomTriple
            self.cyanaSpectra['dimensionTriples']['oneBond'] = connectedAtomTriple
            self.cyanaSpectra['dimensionTriples']['relayed'] = relayAtomTriple

            return

        if self.cyanaSpectra["type"] == "3D-backbone":

            #step 1 identify exp name
            #todo: message to tell user they need to set it
            hetIsotope = self.cyanaSpectra['dimensions']['hetero'][0]
            posDimensions = []

            for dimTriple in self.ccpnSpectra.dimensionTriples:
                if dimTriple[1][0] == hetIsotope:
                    posDimensions.append(dimTriple)

            print(posDimensions)
            #hopefully posDimensions only contains 1 dimension
            if len(posDimensions) == 1:
                heteroAtomTriple = posDimensions[0]
            else:
                print("... something wrong!!")
                print(hetIsotope, self.cyanaSpectra['dimensions'])

            # step 2 identify connected proton
            for mag in self.ccpnSpectra.magnetisationTransfers:
                if (mag[2] != 'onebond'): continue
                if (mag[0] == heteroAtomTriple[2]): connected = mag[1]
                if (mag[1] == heteroAtomTriple[2]): connected = mag[0]
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    if dimTriple[2] == connected:
                        connectedAtomTriple = dimTriple

            # step 3 identify through space nuclei
            for mag in self.ccpnSpectra.magnetisationTransfers:
                if (mag[2] != 'through-space'): continue
                if (mag[0] == connectedAtomTriple[2]): thru = mag[1]
                if (mag[1] == connectedAtomTriple[2]): thru = mag[0]
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    if dimTriple[2] == thru:
                        thruAtomTriple = dimTriple

            self.cyanaSpectra['dimensionTriples'] = {}
            self.cyanaSpectra['dimensionTriples']['hetero'] = heteroAtomTriple
            self.cyanaSpectra['dimensionTriples']['oneBond'] = connectedAtomTriple
            self.cyanaSpectra['dimensionTriples']['throughSpace'] = thruAtomTriple

            return

        if self.cyanaSpectra["type"] == "2D" and (self.cyanaSpectra["cyanaName"] in ['NOESY']):

            # there should only be one but if not get the through-space magnetisation tuple.
            for MagnetisationTransferTuple in self.ccpnSpectra.magnetisationTransfers:
                if (MagnetisationTransferTuple[2] == 'through-space'): break

            ccpnSpectra_dimensionTriples = self.ccpnSpectra.dimensionTriples

            # Create a mapping from dimension to letter
            dimension_to_letter = {triple[2]: triple for triple in ccpnSpectra_dimensionTriples}

            fromTriple = dimension_to_letter[1]
            toTriple = dimension_to_letter[2]

            # Create the dictionary
            self.cyanaSpectra['dimensionTriples'] = {}
            self.cyanaSpectra['dimensionTriples']['from'] = fromTriple
            self.cyanaSpectra['dimensionTriples']['to'] = toTriple

            return

        if self.cyanaSpectra["type"] == "new-type":

            #step 1 identify nonHatom
            hetIsotope = self.cyanaSpectra['dimensions']['hetero'][0]
            posDimensions = []

            # Triples look like (1,H,2)

            for dimTriple in self.ccpnSpectra.dimensionTriples:
                if dimTriple[1][0] == hetIsotope:
                    posDimensions.append(dimTriple)

            if len(posDimensions) == 1:
                heteroAtomTriple = posDimensions[0]
            else:
                print("... something wrong!!")
                print(hetIsotope, self.cyanaSpectra['dimensions'])

            # step 2 identify connected proton
            common = []
            for mag in self.ccpnSpectra.magnetisationTransfers:
                common.append(mag[0])
                common.append(mag[1])

            from collections import Counter

            # Count occurrences
            counter = Counter(common)

            notIndirect = counter.most_common(1)[0]

            for mag in self.ccpnSpectra.magnetisationTransfers:
                if (mag[3] == False): #isIndirect False
                    if (mag[0] == notIndirect): hetero = mag[1]
                    if (mag[1] == notIndirect): hetero = mag[0]
                if (mag[3] == True): #isIndirect True
                    if (mag[0] == notIndirect): indirect = mag[1]
                    if (mag[1] == notIndirect): indirect = mag[0]

            self.cyanaSpectra['dimensionTriples'] = {}
            self.cyanaSpectra['dimensionTriples']['hetero'] = hetero
            self.cyanaSpectra['dimensionTriples']['notIndirect'] = notIndirect
            self.cyanaSpectra['dimensionTriples']['indirect'] = indirect

            return



        return


