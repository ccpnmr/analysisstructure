"""
Cyana Run Manager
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

from ccpn.AnalysisStructure.lib.runManagers.RunManagerABC import RunManagerABC

from ccpn.AnalysisStructure.lib.runManagers.CyanaSpectraMapper import CyanaSpectraMapper

from ccpn.framework.Preferences import CYANA_PATH

from ccpn.ui.gui.widgets.MessageDialog import showWarning
import os


class FlyaRunManager(RunManagerABC):
    """
    Class that maintains Cyana(Flya) structure calculation functionality
    """
    _RUN_TYPE = 'flya'

    # flya-specific

    # program-defs; these are not saved to json
    # "redirect" the RunManagerABC definitions
    _EXECUTABLE1 = CYANA_PATH
    _cyanaPath = RunManagerABC._executable1  # just a better name

    # # program-defs; don't save these to json
    # _cyanaPath = CPath(allow_none=True, default_value=None).tag(
    #                    info='The path of the cyana executable; typically set from preferences',
    #                    saveToJson=False
    #  )

    def __init__(self, project, **kwds):
        """
        :param project: the project instance
        """
        super().__init__(project=project, **kwds)
        # i will just move
        self.cyanaSettings = """echo "$concatenated_peaks" > CALC.cya
echo 'assigncs_accH=0.03                                        ' >> CALC.cya
echo 'assigncs_accC=0.4                                         ' >> CALC.cya
echo 'assigncs_accN=assigncs_accC                               ' >> CALC.cya
echo "tolerance:=$assigncs_accH,$assigncs_accH,$assigncs_accC   " >> CALC.cya

echo 'command select_atoms                                      ' >> CALC.cya
echo '  atom select "* - CZ ?H* @ARG - ?Z* @LYS"                ' >> CALC.cya
echo 'randomseed  := 101                          # random number generator seed' >> CALC.cya

echo "flya assignpeaks=$peaks" >> CALC.cya
    """

    def update_setupCyana(self, new_cyana_path):
        # Shell script template with CYANA_HOME placeholder

        script_template = """#!/bin/sh

# Set the CYANA environment (adjust the path according to your installation)
alias cyana='{cyana_path}'

# Sequence file (ensure this file is present in the script directory or provide the full path)
SEQ_FILE="protein.seq"

# Iterate over each CHAIN NEF file in the current directory
for NEF_FILE in *_chain_ccpn.nef; do
  # Extract the base filename without extension
  BASE_NAME=$(basename "$NEF_FILE" .nef)

  # Create the CALC.cya script for the current NEF file
  cat <<EOF > CALC_${{BASE_NAME}}.cya
read nef $NEF_FILE
write seq $SEQ_FILE
exit
EOF

  # Run CYANA using the CALC_${{BASE_NAME}}.cya script
  cyana < CALC_${{BASE_NAME}}.cya

  # Check if CYANA completed successfully
  if [ $? -eq 0 ]; then
    echo "CYANA run completed successfully for $NEF_FILE."
    #rm -f CALC_${{BASE_NAME}}.cya
   #rm -f $NEF_FILE
  else
    echo "CYANA run failed for $NEF_FILE."
  fi
done

REMOVE_CSL_TAG="_nef_nmr_spectrum.chemical_shift_"

if sed --version >/dev/null 2>&1; then
    SED_CMD="sed -i"
else
    SED_CMD="sed -i ''"
fi

# Iterate over each PEAKLIST NEF file in the current directory
for NEF_FILE in *_pkl_cyana.nef; do
  echo "Processing file: $file"
  if [[ -s $file ]]; then
    $SED_CMD "/^$REMOVE_CSL_TAG/d" "$NEF_FILE"
  # Extract the base filename without extension
  BASE_NAME=$(basename "$NEF_FILE" .nef)
  fi
  echo "------------1--"
  # Create the CALC.cya script for the current NEF file
echo "------------2--"
  cat <<EOF > CALC_${{BASE_NAME}}.cya
read nef $NEF_FILE
EOF

  # Append the peaks writing command
  echo "write peaks ${{BASE_NAME}}.peaks" >> CALC_${{BASE_NAME}}.cya

  echo "exit" >> CALC_${{BASE_NAME}}.cya
  # Run CYANA using the CALC_${{BASE_NAME}}.cya script
  cyana < CALC_${{BASE_NAME}}.cya

  # Check if CYANA completed successfully
  if [ $? -eq 0 ]; then
    echo "CYANA run completed successfully for $NEF_FILE."
    #rm -f CALC_${{BASE_NAME}}.cya
    #rm -f $NEF_FILE
  else
    echo "CYANA run failed for $NEF_FILE."
  fi
done


# Find the sequence file in the current directory
SEQ_FILE=$(ls *.seq 2>/dev/null)

# Check if the sequence file exists
if [ -z "$SEQ_FILE" ]; then
  echo "Sequence file ending with .seq not found!"
  exit 1
fi


# Create the CALC.cya script and add the sequence file command
cat <<EOF > CALC.cya
read seq $SEQ_FILE
EOF

# Initialize a variable to store the concatenated string
concatenated_peaks="peaks        := "

# Iterate over each NEF file in the current directory
for PEAK_FILE in *.peaks; do
  # Append the NEF file name to the concatenated string with a comma
  concatenated_peaks+="$PEAK_FILE, "
done

# Remove the trailing comma and space
concatenated_peaks=${{concatenated_peaks%, }}

# Write the concatenated string to the CALC.cya file

{cyanaSettings}

#echo "write pdb structure.pdb" >> CALC.cya
echo "exit" >> CALC.cya

# Run CYANA using the CALC.cya script
cyana < CALC.cya

# Check if CYANA completed successfully
if [ $? -eq 0 ]; then
  echo "CYANA run completed successfully."
else
  echo "CYANA run failed."
fi


# Find the sequence file in the current directory
SEQ_FILE=$(ls *.seq 2>/dev/null)

# Check if the sequence file exists
if [ -z "$SEQ_FILE" ]; then
  echo "Sequence file ending with .seq not found!"
  exit 1
fi

"""


        # Replace the placeholder {cyana_path} with the new CYANA path
        updated_script = script_template.format(cyana_path=new_cyana_path,
                                                cyanaSettings = self.cyanaSettings
                                                )
        file = os.path.join(self._runPath, 'setupCyana.sh')
        # Save the updated script to setupCyana.sh
        with open(file, 'w') as f:
            f.write(updated_script)

        # make the file executable
        os.chmod(file, 0o755)

        print('Successfully saved the script as setupCyana.sh')

    def setupCalculation(self, useTimeStamp) -> Path:
        """This sets up the xplor_nih structure calculation;
        :return The absolute path to the run directory
        """
        logger = getLogger()

        if self._cyanaPath is None:
            raise RuntimeError('Undefined cyana path')

        # Create a new directory
        self._runPath = self.fetchDirectory()

        fileName = self.chain.name + '_chain_ccpn.nef'
        pathOut = os.path.join(self._runPath, fileName)
        pidList = [self.chain.pid]

        self.project.exportNef(path=pathOut,
                               overwriteExisting=True,
                               skipPrefixes=['ccpn'],
                               expandSelection=False,
                               pidList=pidList)

        # step 1; create the Nef input files for each peaklist

        pklspectra = []
        #print(self.peakLists)
        for peakList in self.peakLists:
            # MessageDialog.showWarning('', peakList)
            pklspectra.append(peakList.spectrum)

        for sp, pkl in zip(pklspectra, self.peakLists):
            # Initialize CyanaSpectraMapper instance
            #print(sp, pkl)
            cy = CyanaSpectraMapper(project=self.project, spectra=sp)

            cy.mapAxis()
            print(cy.cyanaSpectra)
            # self.nefInputPath.stem

            fileName = 'nef_nmr_spectrum_' + cy.ccpnSpectra.name + '`' + str(pkl.serial) + '`' + '_pkl_ccpn.nef'
            print(fileName)
            pathOut = os.path.join(self._runPath, fileName)
            pidList = [self.chain.pid, pkl.pid ]#, pkl.chemicalShiftList.pid]
            print(pidList)
            self.project.exportNef(path=pathOut,
                                   overwriteExisting=True,
                                   skipPrefixes=['ccpn'],
                                   expandSelection=False, includeOrphans=True,
                                   pidList=pidList)

            pathOut = os.path.join(self._runPath, 'nef_nmr_spectrum_' + cy.ccpnSpectra.name + '`' + str(
                pkl.serial) + '`' + '_pkl_ccpn.nef')
            pathNew = os.path.join(self._runPath, 'nef_nmr_spectrum_' + cy.ccpnSpectra.name + '`' + str(
                pkl.serial) + '`' + '_pkl_cyana.nef')
            #print(pathOut, pathNew)
            cyanaExpt = cy.cyanaSpectra['cyanaName']
            f = open(pathOut, 'r')
            inLoop = False
            loopName = ''
            g = open(pathNew, 'w')

            for line in f:
                if '_nef_nmr_spectrum.experiment_type' in line:
                    line = '      _nef_nmr_spectrum.experiment_type            ' + cyanaExpt + '\n'

                if 'loop_' in line:
                    inLoop = True
                if 'stop_' in line:
                    inLoop = False
                    loopName = ''

                if (inLoop == True) and ('_nef' in line):
                    loopName = line.strip().split('.')[0]

                if (inLoop is True) and (loopName == '_nef_spectrum_dimension') and ('_nef' not in line) \
                        and (len(line.strip()) > 10):
                        # get axis dimension from nef line
                        # eg 1  ppm  1H   800.13  4.277867347  10.39588241  circular  true  true
                        # returns "1"
                        axisDim = line.strip()[0]

                        # get the replacement dimension name from cyanaSpectra Mapper
                        for key in cy.cyanaSpectra['dimensionTriples'].keys():
                            dimensionTriple = cy.cyanaSpectra['dimensionTriples'][key]
                            if int(dimensionTriple[2]) == int(axisDim):
                                temp = line.strip().split()
                                temp[2] = cy.cyanaSpectra['dimensions'][key]
                                line = "         " + "  ".join(temp)+'\n'
                                continue

                g.write(line)
            g.close()
            f.close()

        self.update_setupCyana(self._cyanaPath)

        return self._runPath

    def changeCyanaToCCPNatomDimensionNames(self, neffile):
        # swap cyana atom codes eg H1, N ... to CCPN isotopecodes, 1H, 15N
        pathNew = str.replace(neffile,"asn.nef", "asn_ccpn.nef")
        f = open(neffile, 'r')
        inLoop = False
        loopName = ''
        g = open(pathNew, 'w')
        specMapper = CyanaSpectraMapper.spectraMapping
        for line in f:
            if '_nef_nmr_spectrum.experiment_type' in line:
                cyanaExpt = line.strip().split()[1]
                # default value back to cyanaExperiment name
                ccpnExpt = cyanaExpt
                for key, value in specMapper.items():
                    if isinstance(value, dict) and value.get('cyanaName') == cyanaExpt:
                        ccpnExpt = key
                        break

                line = '      _nef_nmr_spectrum.experiment_type            ' + ccpnExpt + '\n'

            if 'loop_' in line:
                inLoop = True
            if 'stop_' in line:
                inLoop = False
                loopName = ''

            if (inLoop == True) and ('_nef' in line):
                loopName = line.strip().split('.')[0]

            if (inLoop is True) and (loopName == '_nef_spectrum_dimension') and ('_nef' not in line) \
                    and (len(line.strip()) > 10):
                # get axis dimension from nef line
                # eg 1  ppm  1H   800.13  4.277867347  10.39588241  circular  true  true

                temp = line.strip().split()

                if temp[2][0] == "H": temp[2] = "1H"
                if temp[2][0] == "N": temp[2] = "15N"
                if temp[2][0] == "C": temp[2] = "13C"

            g.write(line)
        g.close()
        f.close()

        return

    def processAsnPeaks(self, directory):
        # Iterate over files in the given directory asn.nef files in directory.
        for root, _, files in os.walk(directory):
            for file in files:
                if file.endswith("asn.nef"):  # Filter for files ending with "asn.nef"
                    file_path = os.path.join(root, file)
                    # generate new nef files which have CCPN atom codes
                    self.changeCyanaToCCPNatomDimensionNames(neffile=file_path)

    def processCalculation(self):
        """Process the resulting Cyana-generated files;
        """
        #if not self.setupDone:
        #   raise RuntimeError('Setup was not done')

        import pandas as pd
        import re
        import os

        os.chdir(self._runPath)
        # go through and convert all asn.nef to asn_ccpn.nef files with ccpn isotope codes
        self.processAsnPeaks(self._runPath)

        def getPeakFilesFromCalcCya(path='CALC.cya'):
            # Load the content from the file calc.cya
            with open(path, 'r') as file:
                calc_cya_content = file.read()

            # Regular expression to find the peaks line and extract the filenames
            pattern = r'peaks\s*:=\s*([^\n#]+)'
            match = re.search(pattern, calc_cya_content)

            if match:
                peaks_line = match.group(1)
                peaks_files = [file.strip() for file in peaks_line.split(',')]
                return peaks_files
            else:
                print("No peaks line found")
                return []

        def dataframe_to_nef(df: pd.DataFrame, output_file: str, saveframeName: str, header: str):
            """
            Converts a Pandas DataFrame to a NEF saveframe.

            Parameters:
            df (pd.DataFrame): Input DataFrame containing NMR data.
            output_file (str): Path to the output NEF file.
            """
            with open(output_file, 'w') as file:
                # Write the NEF header
                file.write("data_nef_NMR_data\n\n")
                file.write(f"{saveframeName}\n")
                file.write(f"{header}\n")
                # Write the loop header
                file.write("loop_\n")
                for col in df.columns:
                    file.write(f"_{col} \n")

                # Write the data rows
                for _, row in df.iterrows():
                    file.write(" ".join(map(str, row.values)) + "\n")

                # Write the loop and save frame closing
                file.write("stop_\n")
                file.write("save_\n")

        # def parse_final_upl(file_path):
        #     with open(file_path, 'r') as file:
        #         lines = file.readlines()
        #     #print(lines)
        #     # Extract data and metadata
        #     columns = ['Res1', 'Atom1', 'Atom1Name', 'Res2', 'Atom2',
        #                'Atom2Name', 'Value', 'Peak', 'Plist', 'SUP',
        #                'QF']
        #     data = []
        #
        #     for line in lines:
        #         # Split the main part and the comments
        #         main_part, comment_part = line.split('#', 1)
        #         main_values = main_part.split()
        #
        #         # Extract metadata from the comments
        #         comment_values = re.findall(r'(\w+) (\d+\.\d+|\d+)', comment_part)
        #         comment_dict = {key: value for key, value in comment_values}
        #
        #         # Combine the main values with the metadata
        #         combined_values = main_values + [comment_dict.get('peak'), comment_dict.get('plist'),
        #                                          comment_dict.get('SUP'),
        #                                          comment_dict.get('QF')]
        #         data.append(combined_values)
        #
        #     # Convert to pandas DataFrame
        #     df = pd.DataFrame(data, columns=columns)
        #
        #     # Remove 'A' from Res1 and Res2 and convert to integers
        #     df['Res1'] = df['Res1'].str.replace('A', '').astype(int)
        #     df['Res2'] = df['Res2'].str.replace('A', '').astype(int)
        #
        #     df = df.apply(pd.to_numeric, errors='ignore')  # Guess the column types
        #     return df

        # final_upl_df = parse_final_upl('final.upl')

        #print("Final UPL DataFrame:")
        #print(final_upl_df)

        # 1. Add a column at the start with all rows containing "nef_distance_restraint_list1"
        # final_upl_df.insert(0, 'restraint_list_id', 'nef_distance_restraint_list_1')

        # 2. Remove specified columns
        # columns_to_remove = ['Res1', 'Atom1', 'Atom1Name', 'Res2', 'Atom2', 'Atom2Name', 'Value', 'SUP', 'QF']
        # final_upl_df.drop(columns=columns_to_remove, inplace=True)

        # 3. Perform a find-and-replace operation on the Plist column
        peaks_files = getPeakFilesFromCalcCya('CALC.cya')
        #print(peaks_files)
        spectra_names = [file.replace('_pkl_cyana.peaks', '') for file in peaks_files]

        replace_dict = {}
        # for i, name in enumerate(spectra_names):
        #     replace_dict[i + 1] = name
        #     final_upl_df['Plist'].replace(replace_dict, inplace=True)

        # final_upl_df = final_upl_df[['Plist', 'Peak', 'restraint_list_id']]
        # final_upl_df['restraintId'] = final_upl_df.index + 1

        # Rename the columns
        # final_upl_df = final_upl_df.rename(columns={
        #     'Plist'            : 'nef_peak_restraint_link.nmr_spectrum_id',
        #     'Peak'             : 'nef_peak_restraint_link.peak_id',
        #     'restraint_list_id': 'nef_peak_restraint_link.restraint_list_id',
        #     'restraintId'      : 'nef_peak_restraint_link.restraint_id'
        #     })

        # Display the final DataFrame
        #print(final_upl_df.head())

        head = """_nef_peak_restraint_links.sf_category  nef_peak_restraint_links
_nef_peak_restraint_links.sf_framecode  nef_peak_restraint_links\n"""

        # dataframe_to_nef(final_upl_df, 'linkageTable.nef',
        #                  saveframeName="save_nef_peak_restraint_links", header=head)

        def extract_saveframes_from_nef(file_path):
            saveframes = {}
            current_saveframe = None
            current_content = []

            with open(file_path, 'r') as file:

                for line in file:
                    if line.strip().startswith("save_n"):
                        # If we were already in a saveframe, save its content to the dictionary
                        if current_saveframe is not None:
                            saveframes[current_saveframe] = "".join(current_content).strip()
                            current_content = []

                        # Start a new saveframe
                        current_saveframe = line.strip()
                    if current_saveframe is not None and line.strip().startswith("#") == False:
                        current_content.append(line)

                # Add the last saveframe to the dictionary if it exists
                if current_saveframe is not None:
                    saveframes[current_saveframe] = "".join(current_content).strip()

            return saveframes

        def merge_nef_saveframes(folder_path, output_file):
            merged_saveframes = {}

            # Iterate over each file in the folder
            for filename in os.listdir(folder_path):
                if filename.endswith(".nef") and not filename.endswith("asn.nef"):
                    print(filename)
                    file_path = os.path.join(folder_path, filename)
                    saveframes = extract_saveframes_from_nef(file_path)
                    print(saveframes.keys())
                    merged_saveframes.update(saveframes)

            print(merged_saveframes.keys())

            # Write the merged saveframes to the output file
            with open(output_file, 'w') as file:
                # Write save_nef_nmr_meta_data first if it exists
                file.write("data_merged\n")
                file.write("\n")
                if "save_nef_nmr_meta_data" in merged_saveframes:
                    temp = merged_saveframes["save_nef_nmr_meta_data"]
                    merged_saveframes.pop("save_nef_nmr_meta_data")
                    file.write(temp)  # todo: change the timestamp and uuid
                    file.write("\n")

                # Write save_nef_molecular_system second if it exists
                if "save_nef_molecular_system" in merged_saveframes:
                    temp = merged_saveframes["save_nef_molecular_system"]
                    merged_saveframes.pop("save_nef_molecular_system")
                    file.write(temp)
                    file.write("\n")

                # Write the remaining saveframes
                for saveframe_name, content in merged_saveframes.items():
                    file.write(content)
                    file.write("\n")

        merge_nef_saveframes(os.getcwd(), 'merged.nef')

    def _writeCyanaScript(self, scriptPath=None) -> Path:
        """Generate (from template) and write a cyana-script
        :param scriptPath: optional relative path name for script
        :return The absolute path to script as a Path instance
        """

        if scriptPath is not None:
            # optionally define a non-default relative path of the script; i.e. just the filename
            self.scriptPath = scriptPath

        _scriptPath = self.runPath / self.scriptPath
        with _scriptPath.open(mode='w') as fp:
            fp.write(self._getCyanaScript())

        _scriptPath.chmod(0o755)

        return _scriptPath

    def _getCyanaScript(self):
        """:return The cyana script
        """

        return f"""#!/bin/sh

# script goes here
#
{self._cyanaPath} < something
"""
