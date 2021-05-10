"""
WARNING:
Module under implementation. Not working yet.
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (http://www.ccpn.ac.uk) 2014 - 2021"
__credits__ = ("Ed Brooksbank, Luca Mureddu, Timothy J Ragan & Geerten W Vuister")
__licence__ = ("CCPN licence. See http://www.ccpn.ac.uk/v3-software/downloads/license")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification:
#=========================================================================================
__modifiedBy__ = "$Author: Luca Mureddu $"
__dateModified__ = "$Date: 2021-05-07 16:57:12 +0000 (,  07, 2021) $"
__version__ = "$Revision$"
#=========================================================================================
# Created:
#=========================================================================================
__author__ = "$Author: Luca Mureddu $"
__date__ = "$Date: 2021-05-07 16:57:12 +0000 (,  07, 2021) $"
#=========================================================================================
# Start of code
#=========================================================================================

from math import sqrt, atan, acos, radians, cos, exp
from ccpn.core.lib._DistanceRestraintsLib import _getOnebondDataDims
from core.lib._ShiftListToPeakList import _getLinkedResidue, _getRandomCoilShift
from ccpnmodel.ccpncore.lib.assignment.ChemicalShift import getAtomProbability


AllowedIntensityTypes = ['height','volume']
ALLOWED_REF_EXPTS = ['H[{N,HA}]','H{[N]+[HA]}']

ATOM_NAME_DICT = {'H[{N,HA}]':('H','N','CA','HA'),
                  'H{[N]+[HA]}':('H','N','CA','HA')}

ISOTOPE_DICT = {'H':'1H','N':'15N','C':'13C'}

FALLBACK_REF_SHIFTS = {'H':(8.3, 0.6),'HA':(4.2, 0.5)}

twoPi = 6.2831853071795864


def failsafeGetAtomProbability(ccpCode, atomName, ppm):
    probability = getAtomProbability(ccpCode, atomName, ppm)
    if probability is None:
        if atomName in FALLBACK_REF_SHIFTS:
            mean, sd = FALLBACK_REF_SHIFTS[atomName]
            e = (ppm - mean) / sd
            probability = exp(-0.5 * e * e) / (sd * 2.506628274631)
        else:
            probability = 0.0

    return probability

class CalcHnHaCouplingBase(object):
    """
    **Calculate 3J HN-HA Couplings Using an HNHA Experiment**

    This system is designed to efficiently extract 3J coupling information from
    the relative intensities of HA and amide peaks recorded in a quantitative HNHA
    experiment. The couplings may be used, according to the Karplus relationship,
    to estimate the Phi protein backbone dihedral angle.

    The layout is broken down into two tabs: one for the results in the "Spin
    System Table" and an other for setting the various options. Although the user
    can adjust the options at any time the system will automatically perform the
    calculations and fill the results table using the first HNHA peak list it
    comes across.

    For the calculation to be performed the experiment must be set to the specific
    type "H{[N]+[HA]}", which may be set in the Experiment Types tab of the main
    Experiments_ table. It is also assumed that a peak list has been picked in the
    HNHA spectrum, for both the HA cross peaks and the homonuclear diagonal amide
    peaks. For a peak within the selected list to be considered it must be
    assigned to resonances in its amide dimensions *and a spin system*, for
    example using the `Pick & Assign From Roots`_ tool. This spin system
    assignment is the means to achieve the pairing of a diagonal amide peak with a
    corresponding HA peak; if two peaks for the same residue are not in the same
    spin system then the analysis will not be made. The peaks do not have to be
    assigned to particular residues, i.e. they can have anonymous spin system
    numbers. It is also unnecessary to assign the non-amide dimension (e.g. HA
    resonance) of the peaks; the amide and HA peak are automatically distinguished
    by sign and ppm location.

    In the "options" tab the user can switch between different HNHA peak lists,
    control how output data will be made; like where dihedral restraints of
    coupling measurements go (which restraint set), and setup the parameters for
    the estimation of Phi dihedral angles. Changing the Karplus coefficients, to
    change the below curve, will affect the prediction of the Phi dihedral angle.
    The user may wish to adjust this but the defaults are values commonly used
    for protein structures.

    In the main results table clicking on a particular row, assuming the follow
    option and spectrum is selected, will cause the display to show the location
    of peaks for the selected spin system. The 3J coupling values are
    automatically extracted from the relative intensities if the HN (diagonal) and
    HA peaks, according to the method referred to below, whenever the table is
    updated. The coupling measurements may be saved in the CCPN project by using
    [Make Coupling List] - this creates a kind of measurement list which may be
    inspected at any time, without having to repeat any calculations. Making
    "Coupling Restraints" is specifically for 3D structure calculations that know
    how to interpret such information. The dihedral angle estimates that are
    presented are made according to the Karplus curve displayed in the "Options",
    noting that because of its oscillatory nature there may be more than one range
    of possible angles for a particular 3J coupling. The "Only likely angles"
    option can reduce the ambiguity in Phi angle prediction by allowing only
    values that are in the common regions of the Ramachandran plot. Angle
    predictions may be converted into dihedral angle restrains, for use in
    structure calculations, with the [Make Dihedral Restraints] button.

    **Caveats & Tips**

    Because this method relies upon peak intensities, the user should be cautious
    in regions of the spectrum where peak overlap is significant enough to affect
    the size and shape of peaks. Where there is overlap using the peak 'height'
    may perform better than 'volume', but this will not overcome the problem
    entirely.

    Residues may be excluded from restraint and coupling list generation by
    double-clicking in the "Use?" column.

    If a residue or spin system appears to be missing, check that the correct peak
    list is selected (there could be many for one spectrum) and that both peaks
    for a residue are assigned to a spin system in their amide dimensions.

    No special provision is made for glycine residues, but they may be included
    in the analysis using the "Show Glycines" option.

    **Reference**

    The method used by this system closely follows that which is described in the
    following reference:

    *G. W. Vuister and A. Bax (1993). "Quantitative J correlation: a new approach
    for measuring homonuclear three-bond J(HNHa) coupling constants in
    15N-enriched proteins". J. Am. Chem. Soc. 115 (17): 7772-7777*



    """

    def __init__(self, peakList,
                 jCouplingList=None,
                 constraintSet=None,
                 intensityType='height',
                 *args, **kwargs):

        self.peakList = peakList
        self.project = peakList.project
        self.jCouplingList = jCouplingList
        self.constraintSet = constraintSet
        self.peakPair = None
        self.couplingData = None
        
        self.intensityType = intensityType
        self.transferTime = 0.01305
        self.correctionFactor = 0.01305 # correction factor to compensate for differential relaxation
        self.karplusCoef_A = 6.51       # The first coefficient in the Karplus equation; for the cosine^2(angle) term
        self.karplusCoef_B = -1.76      # The second coefficient in the Karplus equation; for the cosine(angle) term
        self.karplusCoef_C = 1.60       # The third coefficient in the Karplus equation; the scalar constant
        self.angleErrorEntry = 30.0     # Width to derive upper and lower bound for dihedral angle restraints
        self._useGlycine = True         # Whether to show Glycine residues in spin system table: defaults off due to two HAs'
        self._onlyLikelyAngles = False

    def extractHnHaCouplingData(self):

        if not self.peakList:
            return []

        kA, kB, kC = self.karplusCoef_A, self.karplusCoef_B, self.karplusCoef_C
        tTime = self.transferTime
        peakList = self.peakList
        spectrum = self.peakList.spectrum

        getBonds = _getOnebondDataDims(spectrum._wrappedData)
        if getBonds and len(getBonds) > 0:
            dims = [dataDim.dim for dataDim in getBonds[0]]
        else:
            dims = []
            msg = 'Contains no one-bond dataDims - possibly wrong experimentType.'
            print('HnHa Coupling error', msg,)

        project = self.project
        atomNames = ATOM_NAME_DICT.get(spectrum.experimentType.upper())
        atomNames = (atomNames[0], atomNames[3])
        invalid = 0
        noise = spectrum.noiseLevel
        useGly = self._useGlycine
        aFilter = self._onlyLikelyAngles
        relaxCorr = self.correctionFactor
        invalidReasons = []

        f = 4 * twoPi * twoPi * tTime * tTime

        degrees = 360 / twoPi

        for dataDim in spectrum._wrappedData.dataDims:
            if dataDim.dim not in dims:
                nonRootDim = dataDim.dim
                break

        ssPeaks = {}
        for peak in peakList.peaks:
            height = getattr(peak, self.intensityType)

            if not height:       
                invalidReasons.append('HNHA Error: no intensity [peak: %s]' % str(peak.pid))
                invalid += 1
                continue

            spinSystem = None
            for dim in dims:
                peakDim = peak.findFirstPeakDim(dim=dim)

                for contrib in peakDim.peakDimContribs:
                    spinSystem0 = contrib.resonance.resonanceGroup

                    if spinSystem0:
                        spinSystem = spinSystem0
                        break
                else:
                    continue

                break

            if spinSystem:
                ppm = peak.findFirstPeakDim(dim=nonRootDim).value
                if not spinSystem in ssPeaks:
                    ssPeaks[spinSystem] = []

                ssPeaks[spinSystem].append((peak, getattr(peak, self.intensityType), height, ppm))

        data = []
        for spinSystem in ssPeaks:
            peaks = ssPeaks[spinSystem]

            residue = spinSystem.residue
            context = [None] * 5

            if residue:
                ccpCode = residue.ccpCode
                molType = residue.molResidue.molType
                prev1 = _getLinkedResidue(residue, 'prev')
                next1 = _getLinkedResidue(residue, 'next')

                if next1:
                    next2 = _getLinkedResidue(next1, 'next')
                else:
                    next2 = None

                if prev1:
                    prev2 = _getLinkedResidue(prev1, 'prev')
                else:
                    prev2 = None

                context = [prev2, prev1, residue, next1, next2]

            elif spinSystem.ccpCode:
                ccpCode = spinSystem.ccpCode
                molType = spinSystem.molType
            else:
                ccpCode = 'Gln'  # TBD: Use generic residue type
                molType = 'protein'

            if ccpCode in ('Pro', 'Hyp'):
                continue

            elif (ccpCode == 'Gly') and not useGly:
                continue

            chemComp = project.findFirstChemComp(molType=molType, ccpCode=ccpCode)
            atomName = atomNames[1]
            if ccpCode == 'Gly' and atomName == 'HA':
                chemAtom = chemComp.findFirstChemAtom(name='HA2')
            else:
                chemAtom = chemComp.findFirstChemAtom(name=atomNames[1])

            coilShift = _getRandomCoilShift(chemAtom, context=context)

            if not hasattr(spinSystem, 'calcHnHaConfirmed'):
                if ccpCode == 'Gly':
                    spinSystem.calcHnHaConfirmed = False
                else:
                    spinSystem.calcHnHaConfirmed = True

            if len(peaks) > 2:
                peaks2 = set()

                for atomName in atomNames:
                    best = None

                    for peak, intensity, height, ppm in peaks:
                        probability = failsafeGetAtomProbability(ccpCode, atomName, ppm)
                        # wb104: 10 Aug 2014: added abs() because intensities can be negative
                        score = abs(intensity) * probability

                        if (best is None) or (score > best[0]):
                            best = (score, peak, intensity, height, ppm)

                    peaks2.add(best[1:])

                peaks = list(peaks2)

            if len(peaks) != 2:
                continue

            peakA, intensityA, heightA, ppmA = peaks[0]
            peakB, intensityB, heightB, ppmB = peaks[1]

            score1 = failsafeGetAtomProbability(ccpCode, atomNames[0], ppmA)
            score2 = failsafeGetAtomProbability(ccpCode, atomNames[0], ppmB)

            if score2 > score1:
                peakA, intensityA, heightA, ppmA = peaks[1]
                peakB, intensityB, heightB, ppmB = peaks[0]

            ratio = intensityB / intensityA

            if ratio > 0:
                invalidReasons.append('HNHA Error: bad ratio [value: %f spin-system: %s]' % (ratio, str(spinSystem)))
                invalid += 1
                continue

            coupling = relaxCorr * atan(sqrt(-ratio)) / (twoPi * tTime)

            sigmaSq = relaxCorr * noise * noise * (1 + (ratio * ratio)) / (
                        -1 * f * ratio * heightA * heightA * (1 - ratio) * (1 - ratio))

            # coupling to phis

            a = kB * kB
            b = 4 * kA * (kC - coupling)

            if b > a:
                invalidReasons.append('HNHA Error: b > a [a: %f b: %f spin-system: %s]' % (a, b, str(spinSystem)))
                invalid += 1
                continue

            x = sqrt(a - b)
            c1 = (kB + x) / (2 * kA)
            c2 = (kB - x) / (2 * kA)

            phis = []

            if abs(c1) <= 1.0:
                acosC1 = acos(c1)
                phis.append(acosC1)
                phis.append(-acosC1)

            if abs(c2) <= 1.0:
                acosC2 = acos(c2)
                phis.append(acosC2)
                phis.append(-acosC2)

            secondaryShift = ppmB - coilShift

            phis = [((phi * degrees + 60) % 360) - 180 for phi in phis]

            if aFilter:
                for phi in phis[::-1]:
                    if (phi > 0):  # and (secondaryShift < -0.2 or secondaryShift > 0.1):
                        phis.pop()
                    elif (secondaryShift < -0.2) and (phi < -120):
                        phis.pop()

            phis.sort()

            datum = (spinSystem, (peakA, peakB),
                     coupling, sqrt(sigmaSq),
                     secondaryShift, phis,
                     ratio, intensityA, intensityB)

            data.append(datum)

        if invalid:
                error = '\n'.join(invalidReasons)
                print('Warning', error)

        return data

    def updateKarplusCurve(self, event=None):

        kA, kB, kC = self.karplusCoef_A, self.karplusCoef_B, self.karplusCoef_C

        if not self.couplingData:
            self.couplingData = couplingData = self.extractHnHaCouplingData()
        else:
            couplingData = self.couplingData

        dataSet = []
        dataSetAppend = dataSet.append

        for angle in range(-180, 181, 2):
            c = cos(radians(angle - 60))
            y = (kA * c * c) + (kB * c) + kC
            dataSetAppend((angle, y))

        dataSetB = []
        dataSetBAppend = dataSetB.append
        for ss, peaks, coupling, couplingError, secShift, phis, ratio, iH, iHa, in couplingData:
            for phi in phis:
                dataSetBAppend((phi, coupling))
        print(dataSet)
        return dataSet



# from ccpn.AnalysisStructure.lib.CalcHnHaCoupling import CalcHnHaCouplingBase
#
# pl = get('PL:hnHa.1')
# sp = project.spectra[0]
#
# chnha = CalcHnHaCouplingBase(pl)
# couplingData = chnha.extractHnHaCouplingData()