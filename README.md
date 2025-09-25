This is the code for the WASP conceptual Earth System Model v3.0 with added carbonate chemistry used for analysing the Zero Emission Commitment in:
Williams, R. G., Goodwin, P., Ceppi, P., Jones, C. D., and MacDougall, A. (2025) A normalised framework for the Zero Emissions Commitment, Biogeosciences.

To compile the C++ code, 
(1) place the WASPv3_ESM_main.cpp, WASPv3_ESM_stored_inputs.cpp, WASPv3_ESM_functions.cpp, carbonatesolver.cpp and carbonglobals.cpp files in a single folder. 
(2) Create a folder within this called RESULTS.
(3) On line 90 of WASPv3_ESM_main.cpp, change the value of 'Future_scenario' to select the scenario (instructions on line 89). The two scenarios used in the paper were numbers 20 and 22.
(4) Compile the C++ code with WASPv3_ESM_main.cpp as the target.
(5) Run the code, and the output will be placed in the directory 'RESULTS'.

Also given are the files needed to generate the figures from WASP used in Williams et al. (2025). The files ZEC_flat10_version.m and ZEC_1pctCO2_version.m will generate the figures when run using Matlab.
You may also open the *.m files in any text editor, extract the arrays and then plot them in another programme.
