"""
Flya Run Manager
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
__dateModified__ = "$dateModified: 2024-11-05 10:49:31 +0000 (Tue, November 05, 2024) $"
__version__ = "$Revision: 3.2.7 $"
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

    # Spectra types list taken from NmrExpPrototype
    # Not used at the moment, as spectra
    ccpnSpectraTypes = {
        'out-and-back HNCAHA'                       : {'atoms'        : ['H', 'N', 'CA', 'HA'],
                                                       'isotope_codes': ['1H', '15N', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        '15N/13C HSQC-TOCSY'                        : {'atoms'        : ['H', 'C', 'H', 'N'],
                                                       'isotope_codes': ['1H', '13C', '1H', '15N'],
                                                       'exp_category' : 'through-bond'},
        'HC J-resolved'                             : {'atoms'        : ['H', 'H', 'C'],
                                                       'isotope_codes': ['1H', '1H', '13C'], 'exp_category': 'other'},
        'adequatenn'                                : {'atoms'        : ['H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HN T1(N)'                                  : {'atoms'       : ['H', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'quantification',
                                                       'dimensions'  : {'H': 'H', 'N': 'N'}},
        'NOESY-COSY'                                : {'atoms'        : ['H', 'H', 'H'],
                                                       'isotope_codes': ['1H', '1H', '1H'],
                                                       'exp_category' : 'through-space'},
        'PHH TOCSY,NOESY'                           : {'atoms'        : ['P', 'H', 'H'],
                                                       'isotope_codes': ['31P', '1H', '1H'],
                                                       'exp_category' : 'through-space'},
        'C-detected CON'                            : {'atoms'       : ['CO', 'N'], 'isotope_codes': ['13C', '15N'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'C': 'CO', 'N': 'N'}},
        'C-detected HBCB/HACACON'                   : {'atoms'        : ['H', 'C', 'CA', 'CO', 'N'],
                                                       'isotope_codes': ['1H', '13C', '13C', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        'T1rho(H) 15N HSQC'                         : {'atoms'       : ['H', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'quantification',
                                                       'dimensions'  : {'H': 'H', 'N': 'N'}},
        'CH,CH3 HSQC'                               : {'atoms'        : ['H', 'C', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        '15NH HSQC -> 13CH/15NH NOESY'              : {'atoms'        : ['H', 'N', 'H', 'C', 'N'],
                                                       'isotope_codes': ['1H', '15N', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        'CH(1) HSQC/HMQC'                           : {'atoms'       : ['H(1)', 'C'], 'isotope_codes': ['1H', '13C'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'H': 'H(1)', 'C': 'C'}},
        'low passHMBC, peak sign from JCH'          : {'atoms'        : ['H', 'C', 'H(2n+1)', 'H(2n)'],
                                                       'isotope_codes': ['1H', '13C', '1H', '1H'],
                                                       'exp_category' : 'through-bond'},
        'out-and-back HACANH'                       : {'atoms'        : ['HA', 'CA', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HP J-resolved'                             : {'atoms'        : ['H', 'H', 'P'],
                                                       'isotope_codes': ['1H', '1H', '31P'], 'exp_category': 'other'},
        'coloc'                                     : {'atoms'       : ['H', 'C'], 'isotope_codes': ['1H', '13C'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'H': 'H', 'C': 'C'}},
        'CaliCaliC (onebond,through-space)'         : {'atoms'        : ['Cali', 'Cali', 'C'],
                                                       'isotope_codes': ['13C', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'HNHHC'                                     : {'atoms'        : ['H', 'N', 'H', 'C'],
                                                       'isotope_codes': ['1H', '15N', '1H', '13C'],
                                                       'exp_category' : 'through-space'},
        'HNCO T1rho(N)'                             : {'atoms'        : ['H', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'quantification',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CO'}},
        'CANCOCX (relayed)'                         : {'atoms'        : ['CA', 'N', 'CO', 'CX'],
                                                       'isotope_codes': ['13C', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        '13C HSQC-TOCSY'                            : {'atoms'        : ['H', 'C', 'H'],
                                                       'isotope_codes': ['1H', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'intra-HNCACO'                              : {'atoms'        : ['H', 'N', 'CA', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'COSY'                                      : {'atoms'       : ['H', 'H'], 'isotope_codes': ['1H', '1H'],
                                                       'exp_category': 'through-bond'},
        'HNC6C5'                                    : {'atoms'        : ['H', 'N', 'Cbase', 'Cbase'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        '15N HSQC/HMQC'                             : {'atoms'       : ['H', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'H': 'H', 'N': 'N'}},
        '15N HSQC-TOCSY, sign by NHn'               : {'atoms'        : ['H', 'N', 'H', 'H(2)', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '15N', '1H', '1H', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HNCACX (relayed)'                          : {'atoms'        : ['H', 'N', 'CA', 'C'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'T2(H) 15N HSQC'                            : {'atoms'       : ['H', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'quantification',
                                                       'dimensions'  : {'H': 'H', 'N': 'N'}},
        'NH(1) HSQC-TOCSY'                          : {'atoms'        : ['H(1)', 'N', 'H'],
                                                       'isotope_codes': ['1H', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'NH,NH3 HSQC'                               : {'atoms'        : ['H', 'N', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'CaliCaliC (relayed,through-space)'         : {'atoms'        : ['Cali', 'Cali', 'C'],
                                                       'isotope_codes': ['13C', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'HBCBCGCDHD'                                : {'atoms'        : ['H', 'Cali', 'Caro', 'Caro', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'PH TOCSY'                                  : {'atoms'       : ['P', 'H'], 'isotope_codes': ['31P', '1H'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'P': 'P', 'H': 'H'}},
        'C-detected HBCB/HACANCO'                   : {'atoms'        : ['H', 'C', 'CA', 'CO', 'N'],
                                                       'isotope_codes': ['1H', '13C', '13C', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        'HPC'                                       : {'atoms'        : ['P', 'H', 'C'],
                                                       'isotope_codes': ['31P', '1H', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'P': 'P', 'H': 'H', 'C': 'C'}},
        'C-detected HBCB/HACAN'                     : {'atoms'        : ['H', 'C', 'CA', 'N'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        '15N/13C HSQC'                              : {'atoms'        : ['H', 'C', 'N'],
                                                       'isotope_codes': ['1H', '13C', '15N'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'C': 'C', 'N': 'N'}},
        'CHHCC'                                     : {'atoms'        : ['C', 'H', 'H', 'C', 'C'],
                                                       'isotope_codes': ['13C', '1H', '1H', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        '15N idept-90'                              : {'atoms'       : ['N', 'H(1)'], 'isotope_codes': ['15N', '1H'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'N': 'N', 'H': 'H(1)'}},
        '15N,13C HSQC-NOESY to labeled'             : {'atoms'        : ['H', 'N', 'C', 'H', 'C', 'N'],
                                                       'isotope_codes': ['1H', '15N', '13C', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        '13C HOESY'                                 : {'atoms'       : ['C', 'H'], 'isotope_codes': ['13C', '1H'],
                                                       'exp_category': 'through-space',
                                                       'dimensions'  : {'C': 'C', 'H': 'H'}},
        '13C DQ'                                    : {'atoms'       : ['C', 'C'], 'isotope_codes': ['13C', '13C'],
                                                       'exp_category': 'through-bond'},
        'TOCSY'                                     : {'atoms'       : ['H', 'H'], 'isotope_codes': ['1H', '1H'],
                                                       'exp_category': 'through-bond'},
        '31P HSQC-TOCSY'                            : {'atoms'        : ['H', 'P', 'H'],
                                                       'isotope_codes': ['1H', '31P', '1H'],
                                                       'exp_category' : 'through-bond'},
        '(H)CACO-NOESY'                             : {'atoms'        : ['H', 'CA', 'CO'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'PCH (relayed)'                             : {'atoms'        : ['P', 'C', 'H'],
                                                       'isotope_codes': ['31P', '13C', '1H'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'P': 'P', 'C': 'C', 'H': 'H'}},
        'out-and-back HNCH'                         : {'atoms'        : ['H', 'N', 'C', 'H'],
                                                       'isotope_codes': ['1H', '15N', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        '13CH HSQC -> 13CH/15NH NOESY'              : {'atoms'        : ['H', 'C', 'H', 'C', 'N'],
                                                       'isotope_codes': ['1H', '13C', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        'out-and-back HNCOCAHA/CBHB'                : {'atoms'        : ['H', 'N', 'CO', 'CA', 'C', 'H'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HNCO T1(N)'                                : {'atoms'        : ['H', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'quantification',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CO'}},
        'Unknown Synonym'                           : {'atoms'        : ['H', 'Cali', 'Caro', 'Caro', 'Caro', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '13C', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'labelled <-> unlabeled NOESY'              : {'atoms'        : ['H', 'H', 'C', 'N', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        'CC COSY; CC (onebond)'                     : {'atoms'       : ['C', 'C'], 'isotope_codes': ['13C', '13C'],
                                                       'exp_category': 'through-bond'},
        'HNCAHA'                                    : {'atoms'        : ['H', 'N', 'CA', 'HA'],
                                                       'isotope_codes': ['1H', '15N', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HCC-TOCSY-NH'                              : {'atoms'        : ['H', 'C', 'CA', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'long range HCC'                            : {'atoms'        : ['H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'TOCSY-HC, sign from CHn'                   : {'atoms'        : ['H', 'H', 'C', 'H(2)', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '1H', '1H'],
                                                       'exp_category' : 'through-bond'},
        'PH[C] TOCSY'                               : {'atoms'        : ['P', 'H', 'C'],
                                                       'isotope_codes': ['31P', '1H', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'P': 'P', 'H': 'H', 'C': 'C'}},
        'H-detected HCP'                            : {'atoms'        : ['H', 'C', 'P'],
                                                       'isotope_codes': ['1H', '13C', '31P'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'C': 'C', 'P': 'P'}},
        'HCCONH'                                    : {'atoms'        : ['H', 'C', 'CO', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'CO-rejected HN HSQC'                       : {'atoms'        : ['H', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CO'}},
        'CCCO'                                      : {'atoms'        : ['C', 'C', 'CO'],
                                                       'isotope_codes': ['13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'NCOCX (through-space)'                     : {'atoms'        : ['N', 'CO', 'C'],
                                                       'isotope_codes': ['15N', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'CACA'                                      : {'atoms'        : ['H', 'CA', 'CA'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        '13C HMBC'                                  : {'atoms'       : ['H', 'C'], 'isotope_codes': ['1H', '13C'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'H': 'H', 'C': 'C'}},
        '13CH -> 12C HSQC-NOESY'                    : {'atoms'        : ['H', 'C', 'H', 'C(0)'],
                                                       'isotope_codes': ['1H', '13C', '1H', '13C'],
                                                       'exp_category' : 'through-space'},
        'HCNH (relayed)'                            : {'atoms'        : ['H', 'C', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        '15N HOESY'                                 : {'atoms'       : ['N', 'H'], 'isotope_codes': ['15N', '1H'],
                                                       'exp_category': 'through-space',
                                                       'dimensions'  : {'N': 'N', 'H': 'H'}},
        '13C HSQC/HMQC'                             : {'atoms'       : ['H', 'C'], 'isotope_codes': ['1H', '13C'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'H': 'H', 'C': 'C'}},
        'HNCOCA/CB'                                 : {'atoms'        : ['H', 'N', 'CO', 'CA', 'C'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        '(H)CANCA'                                  : {'atoms'        : ['H', 'CA', 'N', 'CA'],
                                                       'isotope_codes': ['1H', '13C', '15N', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HCCA-TOCSY-CONH'                           : {'atoms'        : ['H', 'C', 'CA', 'CO', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'out-and-back CACO'                         : {'atoms'       : ['CA', 'CO'], 'isotope_codes': ['13C', '13C'],
                                                       'exp_category': 'through-bond'},
        'CC TOCSY; CC (relayed)'                    : {'atoms'       : ['C', 'C'], 'isotope_codes': ['13C', '13C'],
                                                       'exp_category': 'through-bond'},
        '15N,13C HSQC-NOESY-HSQC'                   : {'atoms'        : ['H', 'N', 'H', 'C'],
                                                       'isotope_codes': ['1H', '15N', '1H', '13C'],
                                                       'exp_category' : 'through-space'},
        'CT-HSQC, peak sign from JCCaliph'          : {'atoms'        : ['H', 'C', 'Cali(2n+1)', 'Cali(2n)'],
                                                       'isotope_codes': ['1H', '13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CONCACX (through-space)'                   : {'atoms'        : ['CO', 'N', 'CA', 'C'],
                                                       'isotope_codes': ['13C', '15N', '13C', '13C'],
                                                       'exp_category' : 'other'},
        'low-pass J 13C HMBC'                       : {'atoms'       : ['H', 'C'], 'isotope_codes': ['1H', '13C'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'H': 'H', 'C': 'C'}},
        'HCC (through-space)'                       : {'atoms'        : ['H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'relayed inept (quaternary C)'              : {'atoms'        : ['H', 'C', 'C', 'H(0)'],
                                                       'isotope_codes': ['1H', '13C', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'NCOCX (relayed)'                           : {'atoms'        : ['N', 'CO', 'C'],
                                                       'isotope_codes': ['15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        '5D cosy, triple-relayed COSY'              : {'atoms'        : ['H', 'H', 'H', 'H', 'H'],
                                                       'isotope_codes': ['1H', '1H', '1H', '1H', '1H'],
                                                       'exp_category' : 'through-bond'},
        'TOCSY-TOCSY'                               : {'atoms'        : ['H', 'H', 'H'],
                                                       'isotope_codes': ['1H', '1H', '1H'],
                                                       'exp_category' : 'through-bond'},
        'NOESY'                                     : {'atoms'       : ['H', 'H'], 'isotope_codes': ['1H', '1H'],
                                                       'exp_category': 'through-space'},
        'T1 H'                                      : {'atoms'       : ['H'], 'isotope_codes': ['1H'],
                                                       'exp_category': 'quantification', 'dimensions': {'H': 'H'}},
        'NCACX (relayed)'                           : {'atoms'        : ['N', 'CA', 'C'],
                                                       'isotope_codes': ['15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'NCC (relayed)'                             : {'atoms'        : ['N', 'C', 'C'],
                                                       'isotope_codes': ['15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        '31P HSQC-NOESY'                            : {'atoms'        : ['H', 'P', 'H'],
                                                       'isotope_codes': ['1H', '31P', '1H'],
                                                       'exp_category' : 'through-space'},
        'out-and-back HNCAHA/CBHB'                  : {'atoms'        : ['H', 'N', 'CA', 'C', 'H'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'T1(H) 15N HSQC'                            : {'atoms'       : ['H', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'quantification',
                                                       'dimensions'  : {'H': 'H', 'N': 'N'}},
        'H-detected HCN'                            : {'atoms'        : ['H', 'C', 'N'],
                                                       'isotope_codes': ['1H', '13C', '15N'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'C': 'C', 'N': 'N'}},
        'intra-HNCA/CB'                             : {'atoms'        : ['H', 'N', 'CA', 'Cali'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CT-HSQC, peak sign from JCC'               : {'atoms'        : ['H', 'C', 'C(2n+1)', 'C(2n)'],
                                                       'isotope_codes': ['1H', '13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'DQ'                                        : {'atoms'        : ['H', 'H', 'H', 'H'],
                                                       'isotope_codes': ['1H', '1H', '1H', '1H'],
                                                       'exp_category' : 'through-bond'},
        'NOESY-NOESY'                               : {'atoms'        : ['H', 'H', 'H'],
                                                       'isotope_codes': ['1H', '1H', '1H'],
                                                       'exp_category' : 'through-space'},
        'H-detected HbCbN'                          : {'atoms'        : ['H', 'Cbase', 'Nbase'],
                                                       'isotope_codes': ['1H', '13C', '15N'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'C': 'Cbase', 'N': 'Nbase'}},
        'NCC (through-space)'                       : {'atoms'        : ['N', 'C', 'C'],
                                                       'isotope_codes': ['15N', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'HC T1(C)'                                  : {'atoms'       : ['H', 'C'], 'isotope_codes': ['1H', '13C'],
                                                       'exp_category': 'quantification',
                                                       'dimensions'  : {'H': 'H', 'C': 'C'}},
        'HNCOCX (relayed)'                          : {'atoms'        : ['H', 'N', 'CO', 'C'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'C-detected HNCO'                           : {'atoms'        : ['H', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CO'}},
        '13C HSQC-TOCSY, sign by CHn'               : {'atoms'        : ['H', 'C', 'H', 'H(2)', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '13C', '1H', '1H', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HCCH-COSY'                                 : {'atoms'        : ['H', 'C', 'C', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'H-bond HNCO'                               : {'atoms'        : ['H', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-space',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CO'}},
        'HNCOCA'                                    : {'atoms'        : ['H', 'N', 'CO', 'CA'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HCC TOCSY; HCC (relayed)'                  : {'atoms'        : ['H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HCACONH'                                   : {'atoms'        : ['H', 'CA', 'CO', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'T2 H'                                      : {'atoms'       : ['H'], 'isotope_codes': ['1H'],
                                                       'exp_category': 'quantification', 'dimensions': {'H': 'H'}},
        'NN (through-space)'                        : {'atoms'       : ['N', 'N'], 'isotope_codes': ['15N', '15N'],
                                                       'exp_category': 'through-space'},
        'NOESY-TOCSY'                               : {'atoms'        : ['H', 'H', 'H'],
                                                       'isotope_codes': ['1H', '1H', '1H'],
                                                       'exp_category' : 'through-space'},
        'HBCB/HACACONH'                             : {'atoms'        : ['H', 'C', 'CA', 'CO', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HN(CA)NH / HNN'                            : {'atoms'        : ['H', 'N', 'CA', 'N', 'H'],
                                                       'isotope_codes': ['1H', '15N', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'J-resolved'                                : {'atoms'       : ['H', 'H'], 'isotope_codes': ['1H', '1H'],
                                                       'exp_category': 'other'},
        'HCC[N]H-TOCSY'                             : {'atoms'        : ['H', 'C', 'C', 'H', 'N'],
                                                       'isotope_codes': ['1H', '13C', '13C', '1H', '15N'],
                                                       'exp_category' : 'through-bond'},
        'NH2 HSQC'                                  : {'atoms'        : ['H', 'N', 'H(2)'],
                                                       'isotope_codes': ['1H', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HsCsNCbHb'                                 : {'atoms'        : ['H', 'Csugar', 'N', 'Cbase', 'H'],
                                                       'isotope_codes': ['1H', '13C', '15N', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'NCACX (through-space)'                     : {'atoms'        : ['N', 'CA', 'C'],
                                                       'isotope_codes': ['15N', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'CaliCaliC (onebond,relayed)'               : {'atoms'        : ['Cali', 'Cali', 'C'],
                                                       'isotope_codes': ['13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'seq HNCA/CB'                               : {'atoms'        : ['H', 'N', 'CA', 'Cali'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CC COSY; CC (n-bond)'                      : {'atoms'       : ['C', 'C'], 'isotope_codes': ['13C', '13C'],
                                                       'exp_category': 'through-bond'},
        '15N,15N HSQC-NOESY-HSQC'                   : {'atoms'        : ['H', 'N', 'H', 'N'],
                                                       'isotope_codes': ['1H', '15N', '1H', '15N'],
                                                       'exp_category' : 'through-space'},
        'NCACO'                                     : {'atoms'        : ['N', 'CA', 'CO'],
                                                       'isotope_codes': ['15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HNCOCANH / HN(C)N'                         : {'atoms'        : ['H', 'N', 'CO', 'CA', 'N', 'H'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HBCB/HACACO'                               : {'atoms'        : ['H', 'C', 'CA', 'CO'],
                                                       'isotope_codes': ['1H', '13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'TOCSY-HN, sign from NHn'                   : {'atoms'        : ['H', 'H', 'N', 'H(2)', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '1H', '15N', '1H', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HNHB'                                      : {'atoms'        : ['H', 'N', 'HB'],
                                                       'isotope_codes': ['1H', '15N', '1H'],
                                                       'exp_category' : 'quantification'},
        'C-detected HBCB/HACA'                      : {'atoms'        : ['H', 'C', 'CA'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'unlabelled ->unlabelled TOCSY'             : {'atoms'        : ['H', 'H', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        '15N,13C HSQC-NOESY to unlabeled'           : {'atoms'        : ['H', 'N', 'C', 'H', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '15N', '13C', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        'CO-detected HCANCO'                        : {'atoms'        : ['H', 'CA', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '13C', '15N', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HCAN'                                      : {'atoms'        : ['H', 'CA', 'N'],
                                                       'isotope_codes': ['1H', '13C', '15N'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'C': 'CA', 'N': 'N'}},
        'HNCA/CB'                                   : {'atoms'        : ['H', 'N', 'CA', 'Cali'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'C-detected HNCOCA'                         : {'atoms'        : ['H', 'N', 'CO', 'CA'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        '12CH/14NH -> H NOESY'                      : {'atoms'        : ['H', 'H', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        'low-pass J 15N HMBC'                       : {'atoms'       : ['H', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'H': 'H', 'N': 'N'}},
        'quaternary carbons'                        : {'atoms'       : ['C', 'H(0)'], 'isotope_codes': ['13C', '1H'],
                                                       'exp_category': 'other', 'dimensions': {'C': 'C', 'H': 'H(0)'}},
        'CH2 HSQC'                                  : {'atoms'        : ['H', 'C', 'H(2)'],
                                                       'isotope_codes': ['1H', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'H-detected HACACON'                        : {'atoms'        : ['H', 'CA', 'CO', 'N'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        'HNCACO'                                    : {'atoms'        : ['H', 'N', 'CA', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'NH(1) TOCSY-HN'                            : {'atoms'        : ['H', 'H(1)', 'N'],
                                                       'isotope_codes': ['1H', '1H', '15N'],
                                                       'exp_category' : 'through-bond'},
        'HNN COSY'                                  : {'atoms'        : ['H', 'N', 'N'],
                                                       'isotope_codes': ['1H', '15N', '15N'],
                                                       'exp_category' : 'through-bond'},
        'H-detected HNCC'                           : {'atoms'        : ['H', 'N', 'C', 'C'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'H-detected HCCON'                          : {'atoms'        : ['H', 'C', 'CO', 'N'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        'HNHA'                                      : {'atoms'        : ['H', 'N', 'HA'],
                                                       'isotope_codes': ['1H', '15N', '1H'],
                                                       'exp_category' : 'quantification'},
        'APT'                                       : {'atoms'        : ['C', 'H(2n+1)', 'H(2n)'],
                                                       'isotope_codes': ['13C', '1H', '1H'], 'exp_category': 'other'},
        'DQ-HNCA'                                   : {'atoms'        : ['H', 'N', 'CA', 'CA'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'NCO'                                       : {'atoms'       : ['N', 'CO'], 'isotope_codes': ['15N', '13C'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'N': 'N', 'C': 'CO'}},
        'HBCB/HACA[CO[N]]HA'                        : {'atoms'        : ['H', 'C', 'CA', 'CO', 'N', 'HA'],
                                                       'isotope_codes': ['1H', '13C', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'out-and-back COCA'                         : {'atoms'       : ['CO', 'CA'], 'isotope_codes': ['13C', '13C'],
                                                       'exp_category': 'through-bond'},
        'HCACO'                                     : {'atoms'        : ['H', 'CA', 'CO'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HC T1rho(C)'                               : {'atoms'       : ['H', 'C'], 'isotope_codes': ['1H', '13C'],
                                                       'exp_category': 'quantification',
                                                       'dimensions'  : {'H': 'H', 'C': 'C'}},
        'H-detected HNCACB'                         : {'atoms'        : ['H', 'N', 'CA', 'CB'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CANCO'                                     : {'atoms'        : ['CA', 'N', 'CO'],
                                                       'isotope_codes': ['13C', '15N', '13C'],
                                                       'exp_category' : 'through-bond'},
        'FH COSY'                                   : {'atoms'       : ['F', 'H'], 'isotope_codes': ['19F', '1H'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'F': 'F', 'H': 'H'}},
        'seqHBCB/HACANH'                            : {'atoms'        : ['H', 'C', 'CA', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        '31P 1D'                                    : {'atoms'       : ['P'], 'isotope_codes': ['31P'],
                                                       'exp_category': 'other', 'dimensions': {'P': 'P'}},
        '13C,13C HSQC-NOESY-HSQC'                   : {'atoms'        : ['H', 'C', 'H', 'C'],
                                                       'isotope_codes': ['1H', '13C', '1H', '13C'],
                                                       'exp_category' : 'through-space'},
        'intra-HNCA'                                : {'atoms'        : ['H', 'N', 'CA'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CA'}},
        'DREAM'                                     : {'atoms'       : ['C', 'C'], 'isotope_codes': ['13C', '13C'],
                                                       'exp_category': 'through-bond'},
        'COCON'                                     : {'atoms'        : ['CO', 'CO', 'N'],
                                                       'isotope_codes': ['13C', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        'H-detected HCC'                            : {'atoms'        : ['H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CO-detected CCCON'                         : {'atoms'        : ['C', 'C', 'CO', 'N'],
                                                       'isotope_codes': ['13C', '13C', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        '13C HSQC-COSY'                             : {'atoms'        : ['H', 'C', 'H'],
                                                       'isotope_codes': ['1H', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HNCA'                                      : {'atoms'        : ['H', 'N', 'CA'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CA'}},
        'deptq-135'                                 : {'atoms'        : ['H', 'H(2n)', 'C', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        '15NH HSQC -> unlabelled NOESY'             : {'atoms'        : ['H', 'N', 'H', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '15N', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        '15N HMBC'                                  : {'atoms'       : ['H', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'H': 'H', 'N': 'N'}},
        '13CH/15NH -> H NOESY'                      : {'atoms'        : ['H', 'H', 'C', 'N'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        '(H)NCANCO'                                 : {'atoms'        : ['H', 'N', 'CA', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C', '15N', '13C'],
                                                       'exp_category' : 'through-bond'},
        'NCOCA'                                     : {'atoms'        : ['N', 'CO', 'CA'],
                                                       'isotope_codes': ['15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'H6/5C6/5C4NH'                              : {'atoms'        : ['H', 'Caro', 'Caro', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'H68C68N19C42'                              : {'atoms'        : ['H', 'Cbase', 'N', 'Cbase'],
                                                       'isotope_codes': ['1H', '13C', '15N', '13C'],
                                                       'exp_category' : 'through-bond'},
        'H5C5C4N3H'                                 : {'atoms'        : ['H', 'Caro', 'Caro', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        '31P HSQC/HMQC'                             : {'atoms'       : ['H', 'P'], 'isotope_codes': ['1H', '31P'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'H': 'H', 'P': 'P'}},
        'out-and-back 15N 2D deptq-135'             : {'atoms'        : ['H', 'H(2n)', 'N', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '1H', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'adequate11'                                : {'atoms'        : ['H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HC T2(C)'                                  : {'atoms'       : ['H', 'C'], 'isotope_codes': ['1H', '13C'],
                                                       'exp_category': 'quantification',
                                                       'dimensions'  : {'H': 'H', 'C': 'C'}},
        'dept-135'                                  : {'atoms'        : ['H', 'H(2)', 'C', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HBCB/HACAN[CO]NH'                          : {'atoms'        : ['H', 'C', 'CA', 'N', 'H', 'CO'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N', '1H', '13C'],
                                                       'exp_category' : 'through-bond'},
        '13CH/15NH -> 12CH/14NH NOESY'              : {'atoms'        : ['H', 'H', 'C', 'N', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        'HN J-resolved'                             : {'atoms'        : ['H', 'H', 'N'],
                                                       'isotope_codes': ['1H', '1H', '15N'], 'exp_category': 'other'},
        'C-detected HCAN'                           : {'atoms'        : ['H', 'CA', 'N'],
                                                       'isotope_codes': ['1H', '13C', '15N'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'C': 'CA', 'N': 'N'}},
        '13CH HSQC -> unlabelled NOESY'             : {'atoms'        : ['H', 'C', 'H', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '13C', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        'HNCO'                                      : {'atoms'        : ['H', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CO'}},
        'HCC[N]H COSY'                              : {'atoms'        : ['H', 'C', 'C', 'H', 'N'],
                                                       'isotope_codes': ['1H', '13C', '13C', '1H', '15N'],
                                                       'exp_category' : 'through-bond'},
        'NCACB'                                     : {'atoms'        : ['N', 'CA', 'Cali'],
                                                       'isotope_codes': ['15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CHHC'                                      : {'atoms'        : ['C', 'H', 'H', 'C'],
                                                       'isotope_codes': ['13C', '1H', '1H', '13C'],
                                                       'exp_category' : 'through-space'},
        'HCCH-TOCSY'                                : {'atoms'        : ['H', 'C', 'C', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'NCACBCX (relayed)'                         : {'atoms'        : ['N', 'CA', 'CB', 'C'],
                                                       'isotope_codes': ['15N', '13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CO-detected HNCO[CA]'                      : {'atoms'        : ['H', 'N', 'CO', 'CA'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'out-and-back 2D deptq-135'                 : {'atoms'        : ['H', 'H(2n)', 'C', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HCC[P]H TOCSY'                             : {'atoms'        : ['H', 'C', 'C', 'H', 'P'],
                                                       'isotope_codes': ['1H', '13C', '13C', '1H', '31P'],
                                                       'exp_category' : 'through-bond'},
        'CBCACO'                                    : {'atoms'        : ['CB', 'CA', 'CO'],
                                                       'isotope_codes': ['13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CCC (relayed,through-space)'               : {'atoms'        : ['C', 'C', 'C'],
                                                       'isotope_codes': ['13C', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'HNNH'                                      : {'atoms'        : ['H', 'N', 'N', 'H'],
                                                       'isotope_codes': ['1H', '15N', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'CaliCaliC (DREAM,through-space)'           : {'atoms'        : ['Cali', 'Cali', 'C'],
                                                       'isotope_codes': ['13C', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'HC HSQC-TOCSY with CHn sign discrimination': {'atoms'        : ['H', 'C', 'H', 'H(2)', 'C', 'H(2n+1)'],
                                                       'isotope_codes': ['1H', '13C', '1H', '1H', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'C-detected HNCACO'                         : {'atoms'        : ['H', 'N', 'CA', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'NH(1) HSQC/HMQC'                           : {'atoms'       : ['H(1)', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'H': 'H(1)', 'N': 'N'}},
        'NHHC'                                      : {'atoms'        : ['N', 'H', 'H', 'C'],
                                                       'isotope_codes': ['15N', '1H', '1H', '13C'],
                                                       'exp_category' : 'through-space'},
        '1H 1D'                                     : {'atoms'       : ['H'], 'isotope_codes': ['1H'],
                                                       'exp_category': 'other', 'dimensions': {'H': 'H'}},
        '15N 1D'                                    : {'atoms'       : ['N'], 'isotope_codes': ['15N'],
                                                       'exp_category': 'other', 'dimensions': {'N': 'N'}},
        'relayed inept'                             : {'atoms'        : ['H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        '13C 1D'                                    : {'atoms'       : ['C'], 'isotope_codes': ['13C'],
                                                       'exp_category': 'other', 'dimensions': {'C': 'C'}},
        'CACBCG'                                    : {'atoms'        : ['CA', 'Cali', 'Cali'],
                                                       'isotope_codes': ['13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CH(1) TOCSY-HC'                            : {'atoms'        : ['H', 'H(1)', 'C'],
                                                       'isotope_codes': ['1H', '1H', '13C'],
                                                       'exp_category' : 'through-bond'},
        'H-detected HNC'                            : {'atoms'        : ['H', 'N', 'C'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'C'}},
        'HNCO T2(N)'                                : {'atoms'        : ['H', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'quantification',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CO'}},
        'HBCB/HACANH'                               : {'atoms'        : ['H', 'C', 'CA', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        '13CH -> 13CH NOESY'                        : {'atoms'        : ['H', 'H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '1H', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'H-detected HNCOCACB'                       : {'atoms'        : ['H', 'N', 'CO', 'CA', 'CB'],
                                                       'isotope_codes': ['1H', '15N', '13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HNC (through-space)'                       : {'atoms'        : ['H', 'N', 'C'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-space',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'C'}},
        '12CH/14NH -> H COSY'                       : {'atoms'        : ['H', 'H', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        '15N/13C HSQC-NOESY'                        : {'atoms'        : ['H', 'C', 'H', 'N'],
                                                       'isotope_codes': ['1H', '13C', '1H', '15N'],
                                                       'exp_category' : 'through-space'},
        'HACAHB'                                    : {'atoms'        : ['HA', 'CA', 'HB'],
                                                       'isotope_codes': ['1H', '13C', '1H'],
                                                       'exp_category' : 'quantification'},
        '13C HSQC-NOESY'                            : {'atoms'        : ['H', 'C', 'H'],
                                                       'isotope_codes': ['1H', '13C', '1H'],
                                                       'exp_category' : 'through-space'},
        'aromatic-selective 13C HSQC'               : {'atoms'        : ['H', 'C', 'Caro'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'C-detected HNCA'                           : {'atoms'        : ['H', 'N', 'CA'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CA'}},
        'T1zz(HN) 15N HSQC'                         : {'atoms'       : ['H', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'quantification',
                                                       'dimensions'  : {'H': 'H', 'N': 'N'}},
        'out-and-back HCNH'                         : {'atoms'        : ['H', 'C', 'N', 'H'],
                                                       'isotope_codes': ['1H', '13C', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        '15N HSQC-TOCSY'                            : {'atoms'        : ['H', 'N', 'H'],
                                                       'isotope_codes': ['1H', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'idept-90'                                  : {'atoms'       : ['C', 'H(1)'], 'isotope_codes': ['13C', '1H'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'C': 'C', 'H': 'H(1)'}},
        'NC (through-space)'                        : {'atoms'       : ['N', 'C'], 'isotope_codes': ['15N', '13C'],
                                                       'exp_category': 'through-space',
                                                       'dimensions'  : {'N': 'N', 'C': 'C'}},
        '12CH -> 12CH NOESY'                        : {'atoms'        : ['H', 'H', 'C(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C'],
                                                       'exp_category' : 'through-space'},
        'HNCH'                                      : {'atoms'        : ['H', 'N', 'C', 'H'],
                                                       'isotope_codes': ['1H', '15N', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'adequate1n'                                : {'atoms'        : ['H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'seqHNCA'                                   : {'atoms'        : ['H', 'N', 'CA'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CA'}},
        '12CH/14NH -> H TOCSY'                      : {'atoms'        : ['H', 'H', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        'HHN through-space'                         : {'atoms'        : ['H', 'H', 'N'],
                                                       'isotope_codes': ['1H', '1H', '15N'],
                                                       'exp_category' : 'through-space'},
        'CC NOESY; CC (through-space)'              : {'atoms'       : ['C', 'C'], 'isotope_codes': ['13C', '13C'],
                                                       'exp_category': 'through-space'},
        'CO-filtered 13C HSQC'                      : {'atoms'        : ['H', 'C', 'CO'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'adequaten1'                                : {'atoms'        : ['H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CANCOCX (through-space)'                   : {'atoms'        : ['CA', 'N', 'CO', 'C'],
                                                       'isotope_codes': ['13C', '15N', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        '14NH -> 14NH NOESY'                        : {'atoms'        : ['H', 'H', 'N(0)'],
                                                       'isotope_codes': ['1H', '1H', '15N'],
                                                       'exp_category' : 'through-space'},
        'CO-detected HCANCO-seq'                    : {'atoms'        : ['H', 'CA', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '13C', '15N', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HNC'                                       : {'atoms'        : ['H', 'N', 'C'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'C'}},
        'TOCSY-HN'                                  : {'atoms'        : ['H', 'H', 'N'],
                                                       'isotope_codes': ['1H', '1H', '15N'],
                                                       'exp_category' : 'through-bond'},
        'relayed proton-detected HCC'               : {'atoms'        : ['H', 'C', 'C'],
                                                       'isotope_codes': ['1H', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'CH(1) HSQC-TOCSY'                          : {'atoms'        : ['H(1)', 'C', 'H'],
                                                       'isotope_codes': ['1H', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'NHHCC'                                     : {'atoms'        : ['N', 'H', 'H', 'C', 'C'],
                                                       'isotope_codes': ['15N', '1H', '1H', '13C', '13C'],
                                                       'exp_category' : 'through-space'},
        'COSY-COSY'                                 : {'atoms'        : ['H', 'H', 'H'],
                                                       'isotope_codes': ['1H', '1H', '1H'],
                                                       'exp_category' : 'through-bond'},
        '19F HOESY'                                 : {'atoms'       : ['F', 'H'], 'isotope_codes': ['19F', '1H'],
                                                       'exp_category': 'through-space',
                                                       'dimensions'  : {'F': 'F', 'H': 'H'}},
        '12CH/14NH -> 12CH/14NH NOESY'              : {'atoms'        : ['H', 'H', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        '15N HSQC-NOESY'                            : {'atoms'        : ['H', 'N', 'H'],
                                                       'isotope_codes': ['1H', '15N', '1H'],
                                                       'exp_category' : 'through-space'},
        'NCA'                                       : {'atoms'       : ['N', 'CA'], 'isotope_codes': ['15N', '13C'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'N': 'N', 'C': 'CA'}},
        '12CH -> H COSY'                            : {'atoms'        : ['H', 'H', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        'CO-selected HN HSQC'                       : {'atoms'        : ['H', 'N', 'CO'],
                                                       'isotope_codes': ['1H', '15N', '13C'],
                                                       'exp_category' : 'through-bond',
                                                       'dimensions'   : {'H': 'H', 'N': 'N', 'C': 'CO'}},
        'T1rho H'                                   : {'atoms'       : ['H'], 'isotope_codes': ['1H'],
                                                       'exp_category': 'quantification', 'dimensions': {'H': 'H'}},
        'NCOCACB'                                   : {'atoms'        : ['N', 'CO', 'CA', 'Cali'],
                                                       'isotope_codes': ['15N', '13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        'HHC NOESY'                                 : {'atoms'        : ['H', 'H', 'C'],
                                                       'isotope_codes': ['1H', '1H', '13C'],
                                                       'exp_category' : 'through-space'},
        'CACO'                                      : {'atoms'       : ['CA', 'CO'], 'isotope_codes': ['13C', '13C'],
                                                       'exp_category': 'through-bond'},
        'TOCSY-HC'                                  : {'atoms'        : ['H', 'H', 'C'],
                                                       'isotope_codes': ['1H', '1H', '13C'],
                                                       'exp_category' : 'through-bond'},
        '12CH -> 12CH TOCSY'                        : {'atoms'        : ['H', 'H', 'C(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C'],
                                                       'exp_category' : 'through-bond'},
        'NC (onebond)'                              : {'atoms'       : ['N', 'C'], 'isotope_codes': ['15N', '13C'],
                                                       'exp_category': 'through-bond',
                                                       'dimensions'  : {'N': 'N', 'C': 'C'}},
        '13CH/15NH -> 13CH/15NH NOESY'              : {'atoms'        : ['H', 'H', 'C', 'N', 'C', 'N'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N', '13C', '15N'],
                                                       'exp_category' : 'through-space'},
        '4D cosy, double-relayed COSY'              : {'atoms'        : ['H', 'H', 'H', 'H'],
                                                       'isotope_codes': ['1H', '1H', '1H', '1H'],
                                                       'exp_category' : 'through-bond'},
        '12CH -> H TOCSY'                           : {'atoms'        : ['H', 'H', 'C(0)', 'N(0)'],
                                                       'isotope_codes': ['1H', '1H', '13C', '15N'],
                                                       'exp_category' : 'through-bond'},
        'HCNCH'                                     : {'atoms'        : ['H', 'C', 'N', 'C', 'H'],
                                                       'isotope_codes': ['1H', '13C', '15N', '13C', '1H'],
                                                       'exp_category' : 'through-bond'},
        'CaliCaliC (DREAM,relayed)'                 : {'atoms'        : ['Cali', 'Cali', 'C'],
                                                       'isotope_codes': ['13C', '13C', '13C'],
                                                       'exp_category' : 'through-bond'},
        '15N HSQC-COSY'                             : {'atoms'        : ['H', 'N', 'H'],
                                                       'isotope_codes': ['1H', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        'HN T2(N)'                                  : {'atoms'       : ['H', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'quantification',
                                                       'dimensions'  : {'H': 'H', 'N': 'N'}},
        'HNNH TOCSY'                                : {'atoms'        : ['H', 'N', 'N', 'H'],
                                                       'isotope_codes': ['1H', '15N', '15N', '1H'],
                                                       'exp_category' : 'through-bond'},
        '19F 1D'                                    : {'atoms'       : ['F'], 'isotope_codes': ['19F'],
                                                       'exp_category': 'other', 'dimensions': {'F': 'F'}},
        'HN T1rho(N)'                               : {'atoms'       : ['H', 'N'], 'isotope_codes': ['1H', '15N'],
                                                       'exp_category': 'quantification',
                                                       'dimensions'  : {'H': 'H', 'N': 'N'}},
        }

    # Full list from Cyana, generated from cyana.lib
    cyanaSpectraTypes = {
        'NOESY'          : {'cyanaName': 'NOESY', 'atoms': ['H1', 'H2'], 'type': '2D-noesy', 'allNucleiDifferent': False},
        'COSY'           : {'cyanaName': 'COSY', 'atoms': ['H1', 'H2'], 'type': '2D', 'allNucleiDifferent': False},
        'NOESYCOSY'      : {'cyanaName': 'NOESYCOSY', 'atoms': ['HNOE', 'H', 'HJ'], 'type': '3D-noesy', 'allNucleiDifferent': False},
        'TOCSY'          : {'cyanaName': 'TOCSY', 'atoms': ['H1', 'H2'], 'type': '2D', 'allNucleiDifferent': False},
        'C13HSQC'        : {'cyanaName' : 'C13HSQC', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        'C13HSQCPOS'     : {'cyanaName' : 'C13HSQCPOS', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        'C13HSQCNEG'     : {'cyanaName' : 'C13HSQCNEG', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        'N15HSQC'        : {'cyanaName' : 'N15HSQC', 'atoms': ['N', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'H': 'H'}},
        'N15NOESY'       : {'cyanaName': 'N15NOESY', 'atoms': ['H', 'HN', 'N'], 'type': '3D-noesy', 'allNucleiDifferent': False},
        'N15NOESYN15HSQC': {'cyanaName': 'N15NOESYN15HSQC', 'atoms': ['N2', 'H1', 'N1'], 'type': '3D-noesy',
                            'allNucleiDifferent'     : False},
        'N15NOESYC13HSQC': {'cyanaName' : 'N15NOESYC13HSQC', 'atoms': ['C', 'HN', 'N'], 'type': '3D-noesy',
                            'allNucleiDifferent'      : True, 'dimensions': {'C': 'C', 'H': 'HN', 'N': 'N'}},
        'C13NOESYN15HSQC': {'cyanaName' : 'C13NOESYN15HSQC', 'atoms': ['N', 'HC', 'C'], 'type': '3D-noesy',
                            'allNucleiDifferent'      : True, 'dimensions': {'N': 'N', 'H': 'HC', 'C': 'C'}},
        'C13NOESYC13HSQC': {'cyanaName': 'C13NOESYC13HSQC', 'atoms': ['C2', 'H1', 'C1'], 'type': '3D-noesy',
                            'allNucleiDifferent'     : False},
        'C13NOESY'       : {'cyanaName': 'C13NOESY', 'atoms': ['H', 'HC', 'C'], 'type': '3D-noesy', 'allNucleiDifferent': False},
        'C13NOESY2D'     : {'cyanaName': 'C13NOESY2D', 'atoms': ['H', 'HC'], 'type': '2D-noesy', 'allNucleiDifferent': False},
        'CCNOESY3D'      : {'cyanaName': 'CCNOESY3D', 'atoms': ['C1', 'C2', 'H1'], 'type': '3D-noesy', 'allNucleiDifferent': False},
        'CCNOESY'        : {'cyanaName': 'CCNOESY', 'atoms': ['H1', 'H2', 'C2', 'C1'], 'type': '4D-noesy',
                            'allNucleiDifferent'     : False},
        'NNNOESY'        : {'cyanaName': 'NNNOESY', 'atoms': ['H1', 'H2', 'N2', 'N1'], 'type': '4D-noesy',
                            'allNucleiDifferent'     : False},
        'NCNOESY'        : {'cyanaName': 'NCNOESY', 'atoms': ['HC', 'HN', 'N', 'C'], 'type': '4D-noesy', 'allNucleiDifferent': False},
        'HNHB'           : {'cyanaName': 'HNHB', 'atoms': ['HN', 'N', 'H'], 'type': '3D', 'allNucleiDifferent': False},
        'HNHA'           : {'cyanaName': 'HNHA', 'atoms': ['HN', 'N', 'H'], 'type': '3D', 'allNucleiDifferent': False},
        'N15TOCSY'       : {'cyanaName': 'N15TOCSY', 'atoms': ['HN', 'N', 'H'], 'type': '3D', 'allNucleiDifferent': False},
        'HCCHTOCSY'      : {'cyanaName': 'HCCHTOCSY', 'atoms': ['HC', 'C', 'H'], 'type': '3D', 'allNucleiDifferent': False},
        'HCCHCOSY'       : {'cyanaName': 'HCCHCOSY', 'atoms': ['HC', 'C', 'H'], 'type': '3D', 'allNucleiDifferent': False},
        'CCHTOCSY'       : {'cyanaName': 'CCHTOCSY', 'atoms': ['H1', 'C1', 'C2'], 'type': '3D', 'allNucleiDifferent': False},
        'CCHCOSY'        : {'cyanaName': 'CCHCOSY', 'atoms': ['H1', 'C1', 'C2'], 'type': '3D', 'allNucleiDifferent': False},
        'HCCH4D'         : {'cyanaName': 'HCCH4D', 'atoms': ['H1', 'C1', 'C2', 'H2'], 'type': '4D', 'allNucleiDifferent': False},
        'HCcCH'          : {'cyanaName': 'HCcCH', 'atoms': ['H1', 'H2', 'C2', 'C1'], 'type': '4D', 'allNucleiDifferent': False},
        'HNcoHA'         : {'cyanaName': 'HNcoHA', 'atoms': ['H', 'HN', 'N'], 'type': '3D', 'allNucleiDifferent': False},
        'HNCA'           : {'cyanaName' : 'HNCA', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'iHNCA'          : {'cyanaName' : 'iHNCA', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HNcoCA'         : {'cyanaName' : 'HNcoCA', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HNcaCO'         : {'cyanaName' : 'HNcaCO', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HNCO'           : {'cyanaName' : 'HNCO', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'CACO'           : {'cyanaName': 'CACO', 'atoms': ['CA', 'CO'], 'type': '2D', 'allNucleiDifferent': False},
        'HCACO'          : {'cyanaName': 'HCACO', 'atoms': ['HC', 'C', 'CO'], 'type': '3D', 'allNucleiDifferent': False},
        'HCAcoN'         : {'cyanaName' : 'HCAcoN', 'atoms': ['HC', 'C', 'N'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HC', 'C': 'C', 'N': 'N'}},
        'CBCANH'         : {'cyanaName' : 'CBCANH', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'CBCANHPOS'      : {'cyanaName' : 'CBCANHPOS', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'CBCANHNEG'      : {'cyanaName' : 'CBCANHNEG', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'iCBCANH'        : {'cyanaName' : 'iCBCANH', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'CBCACOcaHA'     : {'cyanaName': 'CBCACOcaHA', 'atoms': ['C', 'CO', 'HA'], 'type': '3D', 'allNucleiDifferent': False},
        'CBCAcoNH'       : {'cyanaName' : 'CBCAcoNH', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HBHAcoNH'       : {'cyanaName': 'HBHAcoNH', 'atoms': ['HN', 'N', 'H'], 'type': '3D', 'allNucleiDifferent': False},
        'HcaNH'          : {'cyanaName': 'HcaNH', 'atoms': ['H', 'N', 'HN'], 'type': '3D', 'allNucleiDifferent': False},
        'hNcaNH'         : {'cyanaName': 'hNcaNH', 'atoms': ['H1', 'N1', 'N2'], 'type': '3D', 'allNucleiDifferent': False},
        'HncaNH'         : {'cyanaName': 'HncaNH', 'atoms': ['H1', 'N1', 'H2'], 'type': '3D', 'allNucleiDifferent': False},
        'HNcacoNh'       : {'cyanaName': 'HNcacoNh', 'atoms': ['H1', 'N1', 'N2'], 'type': '3D', 'allNucleiDifferent': False},
        'HNcaconH'       : {'cyanaName': 'HNcaconH', 'atoms': ['H1', 'N1', 'H2'], 'type': '3D', 'allNucleiDifferent': False},
        'CcoNH'          : {'cyanaName' : 'CcoNH', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HCcoNH'         : {'cyanaName': 'HCcoNH', 'atoms': ['HN', 'N', 'H'], 'type': '3D', 'allNucleiDifferent': False},
        'HCcoNH4D'       : {'cyanaName': 'HCcoNH4D', 'atoms': ['HN', 'N', 'C', 'HC'], 'type': '4D', 'allNucleiDifferent': False},
        'CBHaro'         : {'cyanaName' : 'CBHaro', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        'CBHDaro'        : {'cyanaName' : 'CBHDaro', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        'CBHEaro'        : {'cyanaName' : 'CBHEaro', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        'NCACB'          : {'cyanaName': 'NCACB', 'atoms': ['N', 'CA', 'C'], 'type': '3D', 'allNucleiDifferent': False},
        'NCACBCX'        : {'cyanaName': 'NCACBCX', 'atoms': ['N', 'CB', 'C'], 'type': '3D', 'allNucleiDifferent': False},
        'NCACALI'        : {'cyanaName': 'NCACALI', 'atoms': ['N', 'CA', 'C'], 'type': '3D', 'allNucleiDifferent': False},
        'NcoCACB'        : {'cyanaName': 'NcoCACB', 'atoms': ['C1', 'C2', 'N'], 'type': '3D', 'allNucleiDifferent': False},
        'CANCOCA'        : {'cyanaName': 'CANCOCA', 'atoms': ['CA', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': False},
        'CANCO'          : {'cyanaName': 'CANCO', 'atoms': ['C', 'N', 'CA'], 'type': '3D', 'allNucleiDifferent': False},
        'NCACO'          : {'cyanaName': 'NCACO', 'atoms': ['N', 'CA', 'C'], 'type': '3D', 'allNucleiDifferent': False},
        'CCC'            : {'cyanaName': 'CCC', 'atoms': ['C1', 'C2', 'C3'], 'type': '3D', 'allNucleiDifferent': False},
        'NCACX'          : {'cyanaName': 'NCACX', 'atoms': ['N', 'CA', 'C'], 'type': '3D', 'allNucleiDifferent': False},
        'NcaCX'          : {'cyanaName' : 'NcaCX', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'NCOCA'          : {'cyanaName': 'NCOCA', 'atoms': ['N', 'CO', 'C'], 'type': '3D', 'allNucleiDifferent': False},
        'NCOCX'          : {'cyanaName': 'NCOCX', 'atoms': ['N', 'CO', 'C'], 'type': '3D', 'allNucleiDifferent': False},
        'NcoCX'          : {'cyanaName' : 'NcoCX', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'NCO'            : {'cyanaName' : 'NCO', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'NCA'            : {'cyanaName' : 'NCA', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'DARR'           : {'cyanaName': 'DARR', 'atoms': ['C1', 'C2'], 'type': '2D', 'allNucleiDifferent': False},
        'PDSD'           : {'cyanaName': 'PDSD', 'atoms': ['C1', 'C2'], 'type': '2D', 'allNucleiDifferent': False},
        'PAIN'           : {'cyanaName' : 'PAIN', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'DREAM'          : {'cyanaName': 'DREAM', 'atoms': ['C1', 'C2'], 'type': '2D', 'allNucleiDifferent': False},
        'DARR20'         : {'cyanaName': 'DARR20', 'atoms': ['C1', 'C2'], 'type': '2D', 'allNucleiDifferent': False},
        'CONCACB'        : {'cyanaName': 'CONCACB', 'atoms': ['CO', 'N', 'CA', 'C'], 'type': '4D', 'allNucleiDifferent': False},
        'coNCA'          : {'cyanaName' : 'coNCA', 'atoms': ['N', 'CA'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'CA'}},
        'CONCA'          : {'cyanaName': 'CONCA', 'atoms': ['CO', 'N', 'CA'], 'type': '3D', 'allNucleiDifferent': False},
        'caNCO'          : {'cyanaName' : 'caNCO', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'CANCOCX'        : {'cyanaName': 'CANCOCX', 'atoms': ['CA', 'N', 'CO', 'C'], 'type': '4D', 'allNucleiDifferent': False},
        }


    """
    Dictionary to map CCPN spectra names to CYANA
    """

    ccpnToCyanaNameTranslator = {}
    ccpnToCyanaNameTranslator['13C HSQC/HMQC'] = "C13HSQC"
    ccpnToCyanaNameTranslator['15N HSQC/HMQC'] = "N15HSQC"
    ccpnToCyanaNameTranslator['13C HSQC-NOESY'] = "C13NOESY"
    ccpnToCyanaNameTranslator['15N HSQC-NOESY'] = "N15NOESY"
    ccpnToCyanaNameTranslator['NOESY'] = "NOESY"
    ccpnToCyanaNameTranslator['CBCACONH'] = "CcoNH"
    

    """
    Dictionary to map CCPN spectra info to CYANA spectra info
    """
    # noinspection PyDictCreation
    # allNucleiDifferent indicates that there is only swop to do for Cyana axis codes (15N == N)

    spectraMapping = {
        'HNCA': {'cyanaName' : 'HNCA', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        '13C HSQC/HMQC'        : {'cyanaName' : 'C13HSQC', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        '15N HSQC/HMQC': {'cyanaName' : 'N15HSQC', 'atoms': ['N', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                          'dimensions': {'N': 'N', 'H': 'H'}},
        'HNcoCA': {'cyanaName' : 'HNcoCA', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                   'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},

        'HNCA/CB': {'cyanaName' : 'CBCANH', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                   'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HNcoCA/CB': {'cyanaName'         : 'CBCAcoNH', 'atoms': ['HN', 'N', 'C'], 'type': '3D',
                      'allNucleiDifferent': True, 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},

        # following are Cyana names and have not yet been updated to CCPN

        'C13HSQCPOS'     : {'cyanaName' : 'C13HSQCPOS', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        'C13HSQCNEG'     : {'cyanaName' : 'C13HSQCNEG', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},

        'N15NOESYC13HSQC': {'cyanaName'         : 'N15NOESYC13HSQC', 'atoms': ['C', 'HN', 'N'], 'type': '3D-noesy',
                            'allNucleiDifferent': True, 'dimensions': {'C': 'C', 'H': 'HN', 'N': 'N'}},
        'C13NOESYN15HSQC': {'cyanaName'         : 'C13NOESYN15HSQC', 'atoms': ['N', 'HC', 'C'], 'type': '3D-noesy',
                            'allNucleiDifferent': True, 'dimensions': {'N': 'N', 'H': 'HC', 'C': 'C'}},

        'iHNCA'          : {'cyanaName' : 'iHNCA', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
         'HNcaCO'         : {'cyanaName' : 'HNcaCO', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HNCO'           : {'cyanaName' : 'HNCO', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'HCAcoN'         : {'cyanaName' : 'HCAcoN', 'atoms': ['HC', 'C', 'N'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HC', 'C': 'C', 'N': 'N'}},

        'CBCANHPOS'      : {'cyanaName'         : 'CBCANHPOS', 'atoms': ['HN', 'N', 'C'], 'type': '3D',
                            'allNucleiDifferent': True, 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'CBCANHNEG'      : {'cyanaName'         : 'CBCANHNEG', 'atoms': ['HN', 'N', 'C'], 'type': '3D',
                            'allNucleiDifferent': True, 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'iCBCANH'        : {'cyanaName'         : 'iCBCANH', 'atoms': ['HN', 'N', 'C'], 'type': '3D',
                            'allNucleiDifferent': True, 'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},

        'CcoNH'          : {'cyanaName' : 'CcoNH', 'atoms': ['HN', 'N', 'C'], 'type': '3D', 'allNucleiDifferent': True,
                            'dimensions': {'H': 'HN', 'N': 'N', 'C': 'C'}},
        'CBHaro'         : {'cyanaName' : 'CBHaro', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        'CBHDaro'        : {'cyanaName' : 'CBHDaro', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        'CBHEaro'        : {'cyanaName' : 'CBHEaro', 'atoms': ['C', 'H'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'C': 'C', 'H': 'H'}},
        'NcaCX'          : {'cyanaName' : 'NcaCX', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'NcoCX'          : {'cyanaName' : 'NcoCX', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'NCO'            : {'cyanaName' : 'NCO', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'NCA'            : {'cyanaName' : 'NCA', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'PAIN'           : {'cyanaName' : 'PAIN', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        'coNCA'          : {'cyanaName' : 'coNCA', 'atoms': ['N', 'CA'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'CA'}},
        'caNCO'          : {'cyanaName' : 'caNCO', 'atoms': ['N', 'C'], 'type': '2D', 'allNucleiDifferent': True,
                            'dimensions': {'N': 'N', 'C': 'C'}},
        }



    # spectraMapping['13C HSQC/HMQC'] = {"cyanaName": "C13HSQC", "type":"2D",
    #                                    "dimensions":{'hetero':'C', 'oneBond':'H'}}
    # spectraMapping['15N HSQC/HMQC'] = {"cyanaName": "N15HSQC", "type":"2D",
    #                                    "dimensions":{'hetero':'N', 'oneBond':'H'}}
    spectraMapping['13C HSQC-NOESY'] = {"cyanaName": "C13NOESY", "type":"3D-noesy",
                                        "dimensions":{'throughSpace':'H', 'oneBond':'HC', 'hetero':'C'}}
    spectraMapping['15N HSQC-NOESY'] = {"cyanaName": "N15NOESY", "type":"3D-noesy",
                                        "dimensions":{'throughSpace':'H', 'oneBond':'HN', 'hetero':'N'}}

    spectraMapping['NOESY'] = {"cyanaName" : "NOESY", "type": "2D",
                                       "dimensions": {'from': 'H1', 'to': 'H2'}}

    spectraMapping['15N HSQC-TOCSY'] = {"cyanaName": "N15TOCSY", "type":"3D-tocsy",
                                        "dimensions":{'relayed':'H', 'oneBond':'HN', 'hetero':'N'}}


    def __init__(self, project, spectra):

        self.project = project

        self.ccpnSpectra = spectra

        self.cyanaSpectra = None

        try:
            cyanaName = self.ccpnToCyanaNameTranslator[self.ccpnSpectra.synonym]
            if self.cyanaSpectraTypes[cyanaName]['allNucleiDifferent'] == True:
                self.cyanaSpectra = {"cyanaName" : cyanaName,
                                     "type": "allNucleiDifferent",
                                     "dimensions": self.cyanaSpectraTypes[cyanaName]['dimensions']}

            else:
                self.cyanaSpectra = self.spectraMapping[self.ccpnSpectra.synonym]
        except:
            showWarning('Experiment Setup error',
                        'Sorry, the experiment type of this spectra is not configured in the macro.')
            t5r4
        if self.cyanaSpectra == None :
            showWarning('Experiment Setup error',
                        'cyanaSpectra is None - probable error becaise the experiment type of this spectra is not configured in the macro.')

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
        self.cyanaSpectra["dimensionTriples"] = {}

        if self.cyanaSpectra["type"] == "allNucleiDifferent":
            # uses the allNucleiDifferent mapping available because the nuclei are unique
            self.cyanaSpectra['dimensionTriples'] = {}

            for key, value in self.cyanaSpectra['dimensions']:
                #go through each spectra dimension and check if it matches the expected
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    # is first letter of the isotope in the dimension triple (eg (1,H2,2) )the same
                    # as the key , if so then set the triple equal to this axis
                    if dimTriple[1][0] == key:
                        self.cyanaSpectra['dimensionTriples'][key] = dimTriple
                        break

            return

        # this code can probably be deleted - left for ref.
        if True == False and self.cyanaSpectra["type"] == "2D" and (self.cyanaSpectra["cyanaName"] in ['C13HSQC', 'N15HSQC']):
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

        if self.cyanaSpectra["type"] == "3D-tocsy":

            # spectraMapping['15N HSQC-TOCSY'] = {"cyanaName" : "N15TOCSY", "type": "3D-tocsy",
            #                                     "dimensions": {'relayed': 'H', 'oneBond': 'HN', 'hetero': 'N'}}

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
                if (mag[2] != 'relayed'): continue
                if (mag[0] == connectedAtom[2]): thru = mag[1]
                if (mag[1] == connectedAtom[2]): thru = mag[0]
                for dimTriple in self.ccpnSpectra.dimensionTriples:
                    if dimTriple[2] == thru:
                        relayAtom = dimTriple

            self.cyanaSpectra['dimensionTriples'] = {}
            self.cyanaSpectra['dimensionTriples']['hetero'] = heteroAtom
            self.cyanaSpectra['dimensionTriples']['oneBond'] = connectedAtom
            self.cyanaSpectra['dimensionTriples']['relayed'] = relayAtom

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

            self.cyanaSpectra['dimensionTriples'] = {}
            self.cyanaSpectra['dimensionTriples']['hetero'] = heteroAtom
            self.cyanaSpectra['dimensionTriples']['oneBond'] = connectedAtom
            self.cyanaSpectra['dimensionTriples']['throughSpace'] = thruAtom

            return

        if self.cyanaSpectra["type"] == "2D" and (self.cyanaSpectra["cyanaName"] in ['NOESY']):

            #spectraMapping['NOESY'] = {"cyanaName" : "NOESY", "type": "2D",
            #                           "dimensions": {'homo': 'H1', 'throughSpace': 'H2'}}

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




        return

