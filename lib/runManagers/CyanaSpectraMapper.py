from ccpn.framework.Application import getApplication
from ccpn.ui.gui.widgets.MessageDialog import showWarning
from ccpn.framework.Preferences import CYANA_PATH
import os

class CyanaSpectraMapper:
    """
    Class that maintains Cyana to CCPN spectra dimension mapping
    """

    """
    Dictionary to map CCPN spectra info to CYANA spectra info
    """
    spectraMapping = {}
    spectraMapping['13C HSQC/HMQC'] = {"cyanaName": "C13HSQC", "type":"2D",
                                       "dimensions":{'hetero':'C', 'oneBond':'H'}}
    spectraMapping['15N HSQC/HMQC'] = {"cyanaName": "N15HSQC", "type":"2D",
                                       "dimensions":{'hetero':'N', 'oneBond':'H'}}
    spectraMapping['13C HSQC-NOESY'] = {"cyanaName": "C13NOESY", "type":"3D-noesy",
                                        "dimensions":{'throughSpace':'H', 'oneBond':'HC', 'hetero':'C'}}
    spectraMapping['15N HSQC-NOESY'] = {"cyanaName": "N15NOESY", "type":"3D-noesy",
                                        "dimensions":{'throughSpace':'H', 'oneBond':'HN', 'hetero':'N'}}


    def __init__(self, project=project, spectra):

        self.project=project

        self.ccpnSpectra = spectra
        try:
            self.cyanaSpectra = self.spectraMapping[spectra.synonym]
        except:
            showWarning('Experiment Setup error', 'Sorry, the experiment type of this spectra is not configured in the macro.')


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
        self.cyanaSpectra["dimensionTriples"] = []
        print(self.ccpnSpectra.dimensionTriples)
        if self.cyanaSpectra["type"] == "2D":
            # step 1 identify nonHatom
            hetIsotope = self.cyanaSpectra['dimensions']['hetero'][0]
            posDimensions = []

            for dimTriple in self.ccpnSpectra.dimensionTriples:
                if dimTriple[1][0] == hetIsotope:
                    posDimensions.append(dimTriple)

            # posDimensions should only contain 1 dimension
            if len(posDimensions) == 1:
                heteroAtom = posDimensions[0]
            else:
                print("... something wrong!!")
                print(hetIsotope, self.cyanaSpectra['dimensions'])

            # step 2 identify connected proton
            conIsotope = self.cyanaSpectra['dimensions']['oneBond'][0]
            posDimensions = []

            for dimTriple in self.ccpnSpectra.dimensionTriples:
                if dimTriple[1][0] == conIsotope:
                    posDimensions.append(dimTriple)

            # hopefully posDimensions only contains 1 dimension
            if len(posDimensions) == 1:
                connectedAtom = posDimensions[0]

                print("hetero: ", heteroAtom, self.cyanaSpectra['dimensions']['hetero'])
                print("connect: ", connectedAtom, self.cyanaSpectra['dimensions']['oneBond'])

            else:
                print("... something wrong!!")
                print(self.cyanaSpectra['dimensions'])

            self.cyanaSpectra['dimensionTriples'] = {}
            self.cyanaSpectra['dimensionTriples']['hetero'] = heteroAtom
            self.cyanaSpectra['dimensionTriples']['oneBond'] = connectedAtom
            return

        if self.cyanaSpectra["type"] == "3D-noesy":

            #step 1 identify nonHatom
            hetIsotope = self.cyanaSpectra['dimensions']['hetero'][0]
            posDimensions = []

            for dimTriple in self.ccpnSpectra.dimensionTriples:
                if dimTriple[1][0] == hetIsotope:
                    posDimensions.append(dimTriple)

            print(posDimensions)
            #hopefully posDimensions only contains 1 dimension
            if len(posDimensions) == 1:
                heteroAtom = posDimensions[0]
            else:
                print("... something wrong!!")
                print(hetIsotope, self.cyanaSpectra['dimensions'])

            # step 2 identify connected proton
            for mag in self.ccpnSpectra.magnetisationTransfers:
                if (mag[2] != 'onebond'): continue
                if (mag[0] == heteroAtom[2]): connected = mag[1]
                if (mag[1] == heteroAtom[2]): connected = mag[0]
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    if dimTriple[2] == connected:
                        connectedAtom = dimTriple

            # step 3 identify through space nuclei
            for mag in self.ccpnSpectra.magnetisationTransfers:
                if (mag[2] != 'through-space'): continue
                if (mag[0] == connectedAtom[2]): thru = mag[1]
                if (mag[1] == connectedAtom[2]): thru = mag[0]
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    if dimTriple[2] == thru:
                        thruAtom = dimTriple

            # print("hetero: ", heteroAtom, self.cyanaSpectra['dimensions']['hetero'])
            # print("connect: ", connectedAtom, self.cyanaSpectra['dimensions']['oneBond'])
            # print("thru: ", thruAtom, self.cyanaSpectra['dimensions']['throughSpace'])

            self.cyanaSpectra['dimensionTriples'] = {}
            self.cyanaSpectra['dimensionTriples']['hetero'] = heteroAtom
            self.cyanaSpectra['dimensionTriples']['oneBond'] = connectedAtom
            self.cyanaSpectra['dimensionTriples']['throughSpace'] = thruAtom

            return

        return
