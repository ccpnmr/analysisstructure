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
__dateModified__ = "$dateModified: 2024-10-09 14:35:46 +0100 (Wed, October 09, 2024) $"
__version__ = "$Revision: 3.2.7 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Ed Brooksbank $"
__date__ = "$Date: 2022-11-23 13:45:03 +0100 (Wed, November 23, 2022) $"
#=========================================================================================
# Start of code
#=========================================================================================

import pandas as pd
from ccpn.core.lib import Pid
from ccpn.core.lib.CcpnSorting import universalSortKey
from ccpn.util.Logging import getLogger


_RESTRAINTTABLE = 'restraintTable'
_VIOLATIONTABLE = 'violationTable'
_VIOLATIONRESULT = 'violationResult'
_RUNNAME = 'runName'


def calculateRestraintAnalysisData(project, options, logger=None):
    """Generate the output dataTable
    """
    # pd.set_option('display.max_columns', None)
    # pd.set_option('display.max_rows', 7)

    _requiredColumns = ['model_id', 'restraint_id', 'atoms', 'violation']
    logger = logger or getLogger()

    logger('~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~')

    # check the parameters
    if not (restraintTable := options.get(_RESTRAINTTABLE)):
        logger('ERROR:   RestraintTable not specified')
        return
    if not (violationTable := options.get(_VIOLATIONTABLE)):
        logger('ERROR:   ViolationTable not specified')
        return
    _df = violationTable.data
    if _df is None:
        logger('ERROR:   ViolationTable contains no data')
        return

    logger(f'  {_df.columns}')

    if _invalidColumns := [col for col in _requiredColumns if col not in _df.columns]:
        logger(f'ERROR:   missing required columns {_invalidColumns}')
        return

    if models := [v for k, v in _df.groupby('model_id', as_index=False)]:
        logger(f'MODELS {len(models)}')
        logger(f'{models[0].columns}')

        restraintsFromModels = []
        targetsFromModels = []

        yield len(models)  # for progress iterator

        # use the serial to get the restraint from the peak - make list for each model just to check is actually working
        for modCount, _mod in enumerate(models):
            restraintsFromModel = []
            restraintsFromModels.append(restraintsFromModel)
            targetsFromModel = []
            targetsFromModels.append(targetsFromModel)

            for serial in _mod['restraint_id']:
                restraintId = Pid.IDSEP.join(('' if x is None else str(x)) for x in (restraintTable.structureData.name, restraintTable.name, serial))
                modelRestraint = project.getObjectsByPartialId(className='Restraint', idStartsWith=restraintId)
                restraintsFromModel.append(modelRestraint[0].pid if modelRestraint else None)
                targetsFromModel.append((modelRestraint[0].targetValue,
                                         modelRestraint[0].lowerLimit,
                                         modelRestraint[0].upperLimit) if modelRestraint else None)

            yield (modCount + 1)  # for progress iterator

        # check all the same
        logger(str(all(restraintsFromModels[0] == resMod for resMod in restraintsFromModels)))

        # calculate statistics for the violations and concatenate into a single dataFrame
        average = pd.concat([v['violation'].reset_index(drop=True) for v in models],
                            ignore_index=True,
                            axis=1).agg(['min', 'max', 'mean', 'std',
                                         lambda x: int(sum(x > 0.3)),
                                         lambda x: int(sum(x > 0.5)), ], axis=1)

        logger('**** average ****')
        logger(str(average))

        # # merge the atom columns - done in nef loader?
        # atoms = models[0]['atom1'].map(str) + ' - ' + models[0]['atom2'].map(str)

        # remove the indexing for the next concat
        _atoms = models[0]['atoms'].reset_index(drop=True)
        average.reset_index(drop=True)

        # ensure that the atoms in each cell
        atoms = pd.Series([' - '.join(sorted(st.split(' - '), key=universalSortKey)) if st else None for st in list(_atoms)])

        logger('**** atoms *****')
        logger(str(atoms))
        pids = pd.DataFrame(restraintsFromModels[0], columns=['pid'])
        targets = pd.DataFrame(targetsFromModels[0], columns=['targetValue', 'lowerLimit', 'upperLimit'])

        # ids = models[0]['restraint_id']
        # subIds = models[0]['restraint_sub_id']

        # build the result dataFrame
        result = pd.concat([pids, atoms, targets, average], ignore_index=True, axis=1)

        # rename the columns (lambda just gives the name 'lambda') - try multiLevel?
        # result.columns = ('RestraintPid', 'Atoms', 'Min', 'Max', 'Mean', 'STD', 'Count>0.3', 'Count>0.5')
        result.columns = ('Restraint Pid', 'Atoms', 'Target Value', 'Lower Limit', 'Upper Limit', 'Min', 'Max', 'Mean', 'STD', 'Count > 0.3', 'Count > 0.5')

        # put into a new dataTable
        if (output := restraintTable.structureData.newViolationTable(name=options.get(_RUNNAME))):
            output.setMetadata(_RESTRAINTTABLE, restraintTable.pid)
            output.setMetadata(_VIOLATIONRESULT, True)
            output.data = result

            logger(f'\n Results in structureData:  {restraintTable.structureData.pid}')
            logger(f' input restraintTable:      {restraintTable.pid}')
            logger(f' input violationTable:      {violationTable.pid}\n')
            logger(f' output violationTable:     {output.pid}\n')

            yield output

    else:
        logger('ERROR:   violationTable contains no models')
