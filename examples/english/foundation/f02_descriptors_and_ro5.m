%[text] # F02: Turn molecular properties into numbers -- descriptors and Lipinski's Ro5
%[text] **The question in chemistry:** From the structural formula alone, how can we estimate whether a compound could become an oral drug (whether it is likely to be absorbed from the gut)?
%[text] **Computer representation:** properties of a molecule as numbers (descriptors: molecular weight, LogP, TPSA, numbers of hydrogen-bond donors and acceptors). LogP is the logarithm of the ratio of solubility in oil and in water; TPSA is the topological polar surface area (the total surface area of the polar atoms, in A^2). Section 3 looks at both definitions and units in detail. Lipinski's Ro5 is simply a rule that sets an upper limit on four of these numbers and counts the violations.
%[text] **The idea of the check:** Do not take the RDKit values on trust. Compare them with the molecular weight calculated by hand from the formula and with the number of hydrogen-bond donors counted on the structure. Also compare them with the values held by a database (ChEMBL), and if some rows disagree, find out why. For the number of Ro5 violations, write the logical expression yourself and confirm that it agrees with the function on every row.
%[text] **Prerequisite:** F01 completed; no extra toolbox (MATLAB only)
%[text] **Raw RDKit calls used:** none (descriptors come from `emk.descriptor.calculate`, Ro5 from `emk.filter.lipinski`)
%[text] **Reference:** Lipinski CA et al. (1997) Adv Drug Deliv Rev 23:3-25. doi:10.1016/S0169-409X(96)00423-1
%%
%[text] ## Section 0: Setup
%[text] Find the EasyMolKit root folder and move there, so the lesson runs from any folder.
emkStarts = string({pwd, fileparts(which("logInfo"))});
if matlab.desktop.editor.isEditorAvailable, emkStarts(end+1) = fileparts(matlab.desktop.editor.getActiveFilename); end
for d = emkStarts
    while ~isfolder(fullfile(d, "src", "+emk")) && d ~= fileparts(d), d = fileparts(d); end
    if isfolder(fullfile(d, "src", "+emk")), cd(d); break; end
end
addpath(genpath("src"));
logSection("F02", "Section 0: Setup", "Foundation L1"); %[output:6b355e76]
emk.setup.initPython(); %[output:285ad8a8]
logInfo("F02: setup complete"); %[output:6deb367a]
%%
%[text] ## Section 1: Calculate descriptors molecule by molecule and compare with hand calculation
logSection("F02", "Section 1: Descriptors against hand calculation", "Foundation L1"); %[output:397f64c8]
%[text] **Meaning in chemistry:** quantities fixed by the structure, such as the molecular weight (the sum of the atomic weights) and the number of hydrogen-bond donors (the number of N-H and O-H).
%[text] **Computer representation:** `emk.descriptor.calculate` returns the descriptors of a molecule object as a struct.
%[text] **Check:** calculate the molecular weight by hand from the formula (a value written by a person) and compare it with the RDKit molecular weight. Compare the hydrogen-bond donors (HBD) with the -OH and -NH counted on the structural formula.
names = ["ethanol", "aspirin", "ibuprofen", "caffeine", "paracetamol"];
smiles = ["CCO", "CC(=O)Oc1ccccc1C(=O)O", "CC(C)Cc1ccc(cc1)C(C)C(=O)O", ...
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "CC(=O)Nc1ccc(O)cc1"];
formulaHand = ["C2H6O", "C9H8O4", "C13H18O2", "C8H10N4O2", "C8H9NO2"];   % formulas written by a person
hbdHand = [1 1 1 0 2];   % -OH, -COOH and -NH counted on the structural formula
atomW = struct("C", 12.011, "H", 1.008, "N", 14.007, "O", 15.999);   % atomic weights
nMol = numel(names);
massHand = zeros(1, nMol);
for i = 1:nMol
    tok = regexp(formulaHand(i), "([A-Z][a-z]?)(\d*)", "tokens");
    for t = 1:numel(tok)
        cnt = str2double(tok{t}{2});
        if isnan(cnt)
            cnt = 1;   % an element without a subscript occurs once
        end
        massHand(i) = massHand(i) + atomW.(tok{t}{1}) * cnt;
    end
end
props = ["MolWt", "LogP", "TPSA", "NumHDonors", "NumHAcceptors", "MolFormula"];
mols = cell(1, nMol);
massRdkit = zeros(1, nMol);
hbdRdkit = zeros(1, nMol);
formulaRdkit = strings(1, nMol);
logpRdkit = zeros(1, nMol);
tpsaRdkit = zeros(1, nMol);
hbaRdkit = zeros(1, nMol);
for i = 1:nMol
    mols{i} = emk.mol.fromSmiles(smiles(i));
    d = emk.descriptor.calculate(mols{i}, props);
    massRdkit(i) = d.MolWt;
    logpRdkit(i) = d.LogP;
    tpsaRdkit(i) = d.TPSA;
    hbdRdkit(i) = d.NumHDonors;
    hbaRdkit(i) = d.NumHAcceptors;
    formulaRdkit(i) = string(d.MolFormula);
end
tbl1 = table(names', massHand', massRdkit', hbdHand', hbdRdkit', logpRdkit', tpsaRdkit', hbaRdkit', ...
    VariableNames=["Name", "MassHand", "MassRdkit", "HbdHand", "HbdRdkit", "LogP", "TPSA", "HBA"]);
disp(tbl1); %[output:9defeb37]
if ~isequal(formulaRdkit, formulaHand)
    error("f02:formulaCheck", "The RDKit formula differs from the formula written by a person");
end
if max(abs(massRdkit - massHand)) > 0.01
    error("f02:massCheck", "The molecular weight differs from the hand calculation by 0.01 or more");
end
if ~isequal(hbdRdkit, hbdHand)
    error("f02:hbdCheck", "The number of hydrogen-bond donors differs from the count on the structure");
end
logInfo("Check 1: formula, molecular weight (difference %.4f or less) and hydrogen-bond donors match the hand calculation", max(abs(massRdkit - massHand))); %[output:8fdd1236]
%[text] **How to read:** HBA (acceptors) is hard to count by hand. There are several definitions, and the number differs between tools (see Section 5). In RDKit, ibuprofen has an HBA of 1 (one site on the carboxylic acid).
%%
%[text] ## Section 2: Calculate them all at once -- does it agree with the one-by-one result?
logSection("F02", "Section 2: Calculate all at once", "Foundation L1"); %[output:995ee0a5]
%[text] **Computer representation:** pass a cell array of molecules to batchCalculate and it returns a table with one row per molecule. Because Python is visited only once, it is fast for thousands of molecules.
%[text] **Check:** type (table, double), shape (number of rows = number of molecules) and values (the same as the one-by-one results).
batchTbl = emk.descriptor.batchCalculate(mols, ["MolWt", "LogP", "TPSA"]);
if ~istable(batchTbl) || height(batchTbl) ~= nMol
    error("f02:batchShape", "The type or number of rows returned by batchCalculate is wrong");
end
if max(abs(batchTbl.MolWt' - massRdkit)) > 1e-9 || max(abs(batchTbl.LogP' - logpRdkit)) > 1e-9 ...
        || max(abs(batchTbl.TPSA' - tpsaRdkit)) > 1e-9
    error("f02:batchValue", "The values calculated together differ from the one-by-one values");
end
logInfo("Check 2: batchCalculate agrees with the one-by-one results for %d molecules", nMol); %[output:8e10d759]
%%
%[text] ## Section 3: What the descriptors mean
logSection("F02", "Section 3: What the descriptors mean", "Foundation L1"); %[output:4d78317d]
%[text] MolWt  molecular weight \[g/mol\]. The larger it is, the harder it is to cross a membrane.
%[text] LogP   logarithm of the octanol-water partition coefficient (lipophilicity). Positive values prefer oil, negative values prefer water. LogP here is an estimate summed up from atom types (Wildman-Crippen method), not a measured value.
%[text] TPSA   topological polar surface area \[A^2\]. The total surface area of the polar atoms (N, O and the H attached to them). Guides: below 140 for oral absorption, below 90 for drugs that reach the brain.
%[text] HBD, HBA  numbers of hydrogen-bond donors and acceptors. The more there are, the more the molecule prefers water and the harder it is to cross a membrane.
%[text] These guides are only rules of thumb. They do not apply to biologics, prodrugs or drugs absorbed by active transport.
%%
%[text] ## Section 4: Ro5 -- four upper limits and the number of violations
logSection("F02", "Section 4: Ro5", "Foundation L1"); %[output:290fc9d5]
%[text] **Meaning in chemistry:** from statistics on oral drugs, Lipinski found four conditions under which absorption becomes poor: molecular weight \> 500, LogP \> 5, HBD \> 5, HBA \> 10 (all multiples of 5, hence the Rule of Five).
%[text] **Computer representation:** the "number of violations", the sum of the results of four comparisons. A molecule passes if it is MaxViolations or less.
%[text] **Check:** does the number of violations from your own logical expression agree with the result of `emk.filter.lipinski` on every row?
smallTbl = table(names', massRdkit', logpRdkit', hbdRdkit', hbaRdkit', ...
    VariableNames=["Name", "MolWt", "LogP", "NumHDonors", "NumHAcceptors"]);
ro5Small = emk.filter.lipinski(smallTbl); %[output:594af8ca]
violHand = (smallTbl.MolWt > 500) + (smallTbl.LogP > 5) + (smallTbl.NumHDonors > 5) ...
    + (smallTbl.NumHAcceptors > 10);
if ~isequal(ro5Small.Violations_Ro5, violHand)
    error("f02:ro5Small", "The number of violations differs from the hand-written expression");
end
disp(ro5Small); %[output:0565b1f3]
logInfo("Check 3: the violations of 5 molecules match the hand-written expression (%d / %d pass)", sum(ro5Small.Pass_Ro5), nMol); %[output:00a0e02f]
%%
%[text] ## Section 5: Apply it to 200 real drugs
logSection("F02", "Section 5: 200 FDA-approved drugs", "Foundation L1"); %[output:99f1ba58]
%[text] `data/list/fda_drugs.csv`: FDA-approved drugs (ChEMBL, CC-BY-SA 3.0). It also has columns of values calculated by ChEMBL (MW, ALogP, HBD, HBA). Compare them with the values recalculated by RDKit from the SMILES to see whether they are the same numbers.
fda = readtable("data/list/fda_drugs.csv", TextType="string");
nFda = height(fda);
validFda = arrayfun(@(s) emk.mol.isValid(s), fda.SMILES);
if any(~validFda)
    error("f02:fdaInvalid", "There is an invalid SMILES");
end
fdaMols = cellfun(@(s) emk.mol.fromSmiles(s), cellstr(fda.SMILES), "UniformOutput", false);
fdaD = emk.descriptor.batchCalculate(fdaMols, ["MolWt", "LogP", "TPSA", "NumHDonors", "NumHAcceptors"]);
logInfo("Read %d FDA-approved drugs and calculated their descriptors", nFda); %[output:8b2c2e98]
%[text] (a) Comparison with the ChEMBL values
nMassAgree = sum(abs(fdaD.MolWt - fda.MolecularWeight) < 0.05);
if nMassAgree ~= nFda
    error("f02:fdaMass", "Some rows have a molecular weight that does not match the ChEMBL value");
end
logpAgree = abs(fdaD.LogP - fda.ALogP) < 0.01;
hasCounterion = contains(fda.SMILES, ".");   % a salt (with a counterion) has "." in its SMILES
nLogpDiff = sum(~logpAgree);
if ~all(hasCounterion(~logpAgree))
    error("f02:fdaLogp", "LogP differs from the ChEMBL value on a row that is not a salt");
end
nHbdDiff = sum(fdaD.NumHDonors ~= fda.HBondDonors);
nHbaDiff = sum(fdaD.NumHAcceptors ~= fda.HBondAcceptors);
logInfo("Check 4: molecular weight matches ChEMBL on %d / %d rows (difference below 0.05)", nMassAgree, nFda); %[output:1de4d426]
logInfo("  Rows where LogP does not match: %d (all salts; ChEMBL probably calculated on the parent molecule without the salt)", nLogpDiff); %[output:54d33eb4]
for k = find(~logpAgree)' %[output:group:7a3bba91]
    logInfo("    %-22s  ChEMBL %6.2f  RDKit %6.2f", fda.Name(k), fda.ALogP(k), fdaD.LogP(k)); %[output:9af49124]
end %[output:group:7a3bba91]
logInfo("  Rows where HBD does not match: %d, rows where HBA does not match: %d", nHbdDiff, nHbaDiff); %[output:7e370c18]
%[text] **How to read:** LogP uses the same formula as ChEMBL, so it matches except for salts. HBA appears to be defined differently, and many rows disagree. Descriptors with the same name are not necessarily the same number if they come from different sources. Use one source when you compare. From here on, only the values RDKit calculates from the SMILES are used.
%[text] (b) Apply the Ro5
ro5Fda = emk.filter.lipinski(fdaD); %[output:24dec0b2]
violFda = (fdaD.MolWt > 500) + (fdaD.LogP > 5) + (fdaD.NumHDonors > 5) + (fdaD.NumHAcceptors > 10);
if ~isequal(ro5Fda.Violations_Ro5, violFda)
    error("f02:ro5Fda", "The number of violations differs from the hand-written expression");
end
nPass = sum(ro5Fda.Pass_Ro5);
logInfo("Check 5: the violations of all 200 drugs match the hand-written expression on every row"); %[output:9ed933ce]
logInfo("Satisfy the Ro5 (0 violations): %d / %d (%.0f%%)", nPass, nFda, 100 * nPass / nFda); %[output:29c9a509]
nViolMw = sum(fdaD.MolWt > 500);
nViolLogp = sum(fdaD.LogP > 5);
nViolHbd = sum(fdaD.NumHDonors > 5);
nViolHba = sum(fdaD.NumHAcceptors > 10);
logInfo("Violations per criterion: MW %d, LogP %d, HBD %d, HBA %d", nViolMw, nViolLogp, nViolHbd, nViolHba); %[output:0060d16d]
violCounts = zeros(1, 5);
for v = 0:4
    violCounts(v + 1) = sum(ro5Fda.Violations_Ro5 == v);
end
logInfo("Distribution of the number of violations (0 to 4): %s", mat2str(violCounts)); %[output:4b253d25]
%[text] (c) If one violation is allowed
ro5Relaxed = emk.filter.lipinski(fdaD, MaxViolations=1); %[output:14f60928]
nPassRelaxed = sum(ro5Relaxed.Pass_Ro5);
logInfo("Allowing up to 1 violation: %d / %d (%.0f%%), %d more than with 0 violations", ... %[output:group:971e8175] %[output:6aefb63c]
    nPassRelaxed, nFda, 100 * nPassRelaxed / nFda, nPassRelaxed - nPass); %[output:group:971e8175] %[output:6aefb63c]
%[text] **(d) Figure:** MW and LogP
figure("Name", "F02 MW vs LogP"); %[output:102af59a]
hold on; %[output:102af59a]
passIdx = ro5Fda.Pass_Ro5;
scatter(fdaD.LogP(passIdx), fdaD.MolWt(passIdx), 30, [0.15 0.55 0.85], "filled", "MarkerFaceAlpha", 0.6); %[output:102af59a]
scatter(fdaD.LogP(~passIdx), fdaD.MolWt(~passIdx), 50, [0.9 0.45 0.1], "^", "filled"); %[output:102af59a]
xline(5, "r--"); %[output:102af59a]
yline(500, "r--"); %[output:102af59a]
hold off; %[output:102af59a]
legend({"Ro5 pass", "Ro5 fail"}, "Location", "northwest"); %[output:102af59a]
xlabel("LogP (lipophilicity)"); %[output:102af59a]
ylabel("Molecular weight [g/mol]"); %[output:102af59a]
title("FDA-approved drugs: MW and LogP"); %[output:102af59a]
grid("on"); %[output:102af59a]
%[text] (e) Drugs that break the Ro5
failTbl = ro5Fda(~ro5Fda.Pass_Ro5, :);
failTbl.Name = fda.Name(~ro5Fda.Pass_Ro5);
failTbl = sortrows(failTbl, ["Violations_Ro5", "MolWt"], ["descend", "descend"]);
nShow = min(5, height(failTbl));
logInfo("The %d approved drugs breaking the Ro5 with the most violations:", nShow); %[output:0443f1e2]
for k = 1:nShow %[output:group:0ba723cb]
    logInfo("  %-22s  MW %6.1f  LogP %5.2f  HBD %d  HBA %d  violations %d", failTbl.Name(k), ... %[output:2eef019b]
        failTbl.MolWt(k), failTbl.LogP(k), failTbl.NumHDonors(k), failTbl.NumHAcceptors(k), ... %[output:2eef019b]
        failTbl.Violations_Ro5(k)); %[output:2eef019b]
end %[output:group:0ba723cb]
%[text] **How to read:** the Ro5 is a guide for small molecules absorbed by passive diffusion. Large cyclic natural products, antibiotics and drugs absorbed by active transport have been approved despite violations. Passing does not guarantee an oral drug.
%%
%[text] ## Section 6: Summary
logSection("F02", "Section 6: Summary", "Foundation L1"); %[output:7d3137b6]
logInfo("1. Descriptors are numbers fixed by the structure. Check them by hand from the formula and by counting -OH and -NH."); %[output:0ac3f91a]
logInfo("2. Descriptors with the same name differ if their source (formula) differs. We saw this with LogP and HBA."); %[output:607fe1fd]
logInfo("3. The Ro5 just adds up four comparisons. A hand-written expression reproduces it, and passing is a guide, not a guarantee."); %[output:21a60380]
logInfo("4. A salt has a counterion in its SMILES. LogP then differs from the value calculated on the parent molecule."); %[output:32cc463d]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:6b355e76]
%   data: {"dataType":"text","outputData":{"text":"[08:54:40][INFO]  --- F02 | Section 0: Setup  [Foundation L1] ---\n","truncated":false}}
%---
%[output:285ad8a8]
%   data: {"dataType":"text","outputData":{"text":"[08:54:40][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:6deb367a]
%   data: {"dataType":"text","outputData":{"text":"[08:54:40][INFO]  F02: setup complete\n","truncated":false}}
%---
%[output:397f64c8]
%   data: {"dataType":"text","outputData":{"text":"[08:54:40][INFO]  --- F02 | Section 1: Descriptors against hand calculation  [Foundation L1] ---\n","truncated":false}}
%---
%[output:9defeb37]
%   data: {"dataType":"text","outputData":{"text":"        Name         MassHand    MassRdkit    HbdHand    HbdRdkit     LogP      TPSA     HBA\n    _____________    ________    _________    _______    ________    _______    _____    ___\n\n    \"ethanol\"         46.069      46.069         1          1        -0.0014    20.23     1 \n    \"aspirin\"         180.16      180.16         1          1         1.3101     63.6     3 \n    \"ibuprofen\"       206.28      206.28         1          1         3.0732     37.3     1 \n    \"caffeine\"        194.19      194.19         0          0        -1.0293    61.82     3 \n    \"paracetamol\"     151.16      151.16         2          2         1.3506    49.33     2 \n\n","truncated":false}}
%---
%[output:8fdd1236]
%   data: {"dataType":"text","outputData":{"text":"[08:54:41][INFO]  Check 1: formula, molecular weight (difference 0.0000 or less) and hydrogen-bond donors match the hand calculation\n","truncated":false}}
%---
%[output:995ee0a5]
%   data: {"dataType":"text","outputData":{"text":"[08:54:41][INFO]  --- F02 | Section 2: Calculate all at once  [Foundation L1] ---\n","truncated":false}}
%---
%[output:8e10d759]
%   data: {"dataType":"text","outputData":{"text":"[08:54:42][INFO]  Check 2: batchCalculate agrees with the one-by-one results for 5 molecules\n","truncated":false}}
%---
%[output:4d78317d]
%   data: {"dataType":"text","outputData":{"text":"[08:54:42][INFO]  --- F02 | Section 3: What the descriptors mean  [Foundation L1] ---\n","truncated":false}}
%---
%[output:290fc9d5]
%   data: {"dataType":"text","outputData":{"text":"[08:54:42][INFO]  --- F02 | Section 4: Ro5  [Foundation L1] ---\n","truncated":false}}
%---
%[output:594af8ca]
%   data: {"dataType":"text","outputData":{"text":"[08:54:42][INFO]  lipinski: 5 \/ 5 row(s) pass Ro5 (MaxViolations=0)\n","truncated":false}}
%---
%[output:0565b1f3]
%   data: {"dataType":"text","outputData":{"text":"        Name         MolWt      LogP      NumHDonors    NumHAcceptors    Violations_Ro5    Pass_Ro5\n    _____________    ______    _______    __________    _____________    ______________    ________\n\n    \"ethanol\"        46.069    -0.0014        1               1                0            true   \n    \"aspirin\"        180.16     1.3101        1               3                0            true   \n    \"ibuprofen\"      206.28     3.0732        1               1                0            true   \n    \"caffeine\"       194.19    -1.0293        0               3                0            true   \n    \"paracetamol\"    151.16     1.3506        2               2                0            true   \n\n","truncated":false}}
%---
%[output:00a0e02f]
%   data: {"dataType":"text","outputData":{"text":"[08:54:42][INFO]  Check 3: the violations of 5 molecules match the hand-written expression (5 \/ 5 pass)\n","truncated":false}}
%---
%[output:99f1ba58]
%   data: {"dataType":"text","outputData":{"text":"[08:54:42][INFO]  --- F02 | Section 5: 200 FDA-approved drugs  [Foundation L1] ---\n","truncated":false}}
%---
%[output:8b2c2e98]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]  Read 200 FDA-approved drugs and calculated their descriptors\n","truncated":false}}
%---
%[output:1de4d426]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]  Check 4: molecular weight matches ChEMBL on 200 \/ 200 rows (difference below 0.05)\n","truncated":false}}
%---
%[output:54d33eb4]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]    Rows where LogP does not match: 4 (all salts; ChEMBL probably calculated on the parent molecule without the salt)\n","truncated":false}}
%---
%[output:9af49124]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]      CARBACHOL               ChEMBL  -0.21  RDKit  -3.21\n[08:55:02][INFO]      VALPROATE SODIUM        ChEMBL   2.29  RDKit  -2.04\n[08:55:02][INFO]      CROMOLYN SODIUM         ChEMBL   2.11  RDKit  -6.55\n[08:55:02][INFO]      AMPHETAMINE SULFATE     ChEMBL   1.58  RDKit   0.92\n","truncated":false}}
%---
%[output:7e370c18]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]    Rows where HBD does not match: 3, rows where HBA does not match: 27\n","truncated":false}}
%---
%[output:24dec0b2]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]  lipinski: 176 \/ 200 row(s) pass Ro5 (MaxViolations=0)\n","truncated":false}}
%---
%[output:9ed933ce]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]  Check 5: the violations of all 200 drugs match the hand-written expression on every row\n","truncated":false}}
%---
%[output:29c9a509]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]  Satisfy the Ro5 (0 violations): 176 \/ 200 (88%)\n","truncated":false}}
%---
%[output:0060d16d]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]  Violations per criterion: MW 14, LogP 11, HBD 4, HBA 9\n","truncated":false}}
%---
%[output:4b253d25]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]  Distribution of the number of violations (0 to 4): [176 13 8 3 0]\n","truncated":false}}
%---
%[output:14f60928]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]  lipinski: 189 \/ 200 row(s) pass Ro5 (MaxViolations=1)\n","truncated":false}}
%---
%[output:6aefb63c]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]  Allowing up to 1 violation: 189 \/ 200 (94%), 13 more than with 0 violations\n","truncated":false}}
%---
%[output:102af59a]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aey9C5heV3nf+858c9fFulgznrGNhSAGDMI2gUoFLEPiECBVmxLHh4gejprmOU\/P0\/OEAuVpKUlPT1CSnioxJ+mF05aTNKRViXM7QS0XE0JIgsHGYFLhBgPybWR5LMuSPNKMNJrb2b89ekdr9uzvftv7+\/7gv9Za77q9739tfeuvtfe3v95l\/U8MiAExIAbEgBgQAzljoNf0PzEgBsSAGBADYqBKBtS83QxIwLR7BTS\/GBADYkAMiAExUDUDEjBVU6YOYkAMiIH2MyAPxEC3MyAB0+1XgOIXA2JADIgBMZBDBiRgcrhoclkMtJ8BeSAGxIAYaC8DEjDt5V+ziwExIAbEgBgQAzUwIAFTA2nq0n4G5IEYEANiQAx0NwMSMN29\/opeDIgBMSAGxEAuGZCAqWnZ1EkMiAExIAbEgBhoJwMSMO1kX3OLATEgBsSAGOgmBhoYqwRMA8nUUPlkYNeuXZYGoilmpy4J2iZtnVquNNZK2zWTp3I+eL2n7ku5srdrRJqcy8csZvf6alPGS0O146i9GMgCAxIwWVgF+dB2Bh5\/\/HFLwp1K2tkAvM5TbLQjdZvS7DBQbF2K2bPjeeM94TpNoot4aDyhGrFtDEjAtI16TZxXBvjw1wd+9lZPa5K9NZFHYqCZDEjANJNdjS0GSjDAhhvCm4Y28pXYaUNbQB6QD4ENYCN1hGXyIbwNaTE7dSHS2mGjDSnwPGkIr8NGHnieFGBzUHYgLD2fTKmjT2injN1t5LFRJg3L2IqBtiG8HTbypA7DcAVuI71iqjqhb4hwALdjI08qiIFOYkACppNWU7HUzAAf8CGqGYh+bHb0IaVMHpBPA3W0DUE77KBaO329D\/3DstuxUVcM1HtbT7HRntRtpNjSUKpdWJfWN7SFbT1PvefxAVDG3mwwD\/OlzYM9BG29Hfm0uqTd21eTJsdgHmyMQUoZeB47oJwE7agTxECeGJCAydNqydemMcAHeIhGTRSOGeZ9\/HAjcVstKWNX0K9sk9Af8mU7VNGgGh9py\/yAvE9DHltY9nw7U3xyhH7gb1huVZ553R\/y4byUkwjrlRcDeWFAAiYvKyU\/M8kAmwSOkTq8TFoKtA83klJtG1nHnMzNmKSUyQPySWBvNdwvfEnOjY16kKwrVfZ+tKEvZfL1wsdiPFDveI3oH\/rUiPE0hhjIIgMSMFlclU71qUPi8s3Bw2HTSsLr8p4Sa6tiSM5F2eE+UCbvfHsZW5inXAsYl3FI6U8alrHlBfjtyIvP8lMMVMNArgUMfzmTwWID9dqT\/VXuXga4nkKwqTWCDcYJxw3HDO2087pidq\/3lD5hW\/LYkvVpNto6vJ7UbaQ+TjKttB39km0pY3dQdviclMk7KIftPV8spT19SYu1qdbOWIzpqKR\/NX183DBljuQY1GOjDpB3UIdNEAOdxEBuBUzaX0hsaX9hr9jj93yQ9wUkn9be65V2BwNcA8UipS6JsC11Ydnzxexe7yntQqTZ3UZarC11SYRtyafVp9lo6wjr3eZpWBfmvd5T6siTJoHdQR15T\/n76XC711EGlMsh2a7ectp8jBmCNpRJQ4Q28iHCdp4P68N8sfrQ7tyR0pc6T8kLYiDvDORWwOgvYt4vPfkvBkozwN9xR+mWqk1jwLkjTauXTQxUzkA2W+ZWwGSTTnklBupnoNiGU8xe\/4waQQyIATGQPwYkYPK3ZvJYDIgBMdBVDChYMZDGgARMGisJ24kTJyzEwsKCCeJA14CuAV0DugbycA0ktrSOKUrAlFlKhMuHPvQh27dv3yoOHTpkk5OTucYTTzxhjz76qJHmPZbQf+JRXPm5NvOxXrXx2amxtTKuk488Ymf+zb8x0vDveTPyrYyrGf4XG5O4nnzyyfgf3WW2u9xVS8CUWTIEzIMPPmiHDx+2I0eOxDh48KCNj4\/nGtdee60NDg7mOoa0NVBc+bouO3W9uDY7NbZWxjUafT5v\/\/znbXR0tOmfVa2Mi+ujVSCu+fn5iMnO+6+jBAwPOfKVQUDel4s8NkC+nN3rw3TPnj22d+\/eGDt37rShoaFcY3h4OBYweY8j6X8nxkWMiit\/f9+0Zo1Zs0KhYEPR5xV\/D5qJTl6vvr6+cDvrmHyuBUwoRnxFsAEve4oNeNlTbMDLSsWAGBADYkAMiIHsM5BrAZN9ejvBQ8UgBsSAGGgTA7t3mx09atE9pDY5oGmzzIAETJZXR76JATEgBsSAGBADqQxkXsCkei2jGBADYkAMiAEx0NUMSMB09fIreDEgBsSAGOhQBjo+LAmYjl9iBSgGxIAYEANioPMYkIDpvDVVRGJADIiB9jPQCA+OHTPbv9\/s1KlGjKYxOowBCZgGLygvvssDpqamDNTra4Pp03BiQAyIATEgBipiQAKmIpoqa4QYSP7sQPgTBFnK\/9AP\/ZC95z3vMdJ6\/Pqpn\/qp+HeiKmNIrcRAyxjQRGJADHQ4AxIwDVxgBEzyZwf85wc6MX3f+95nxNtACjWUGBADYkAMiIGKGJCAqYim6hqFPzvgPz9QSXrgwAFLoly\/atuXG6+aeuKsjpkuaq1QxYAYEANioKkMSMA0ld6rg5+7uGiPnLy4iqs1a3P8rEEIfr9pbYv1pbD9+lpZxEB3MXD5+Fe7K2BFKwa6lAEJmBYsPOLlN75x1v7w0elV3PsXp+2Js5ermh0x4wg7ptjCavN60rCCMkizhXbyjrCt8mIgawwgXl74+N1GmjXf5I8YEAONZUACprF8rhvNxQtpWEkZQRPayLtQ8JTTFbeTd1CPHaTZsIdItqF\/KRt19A\/buQ27IAayxsDimUk7f\/+vxm55Ghf0hxgQAx3JQHMETEdSVVtQZy8tGmIlrTd2biuFdYgER2gvlqdtsbpSdvohToC3q9Tm7ZWKgSwxwKkLwCfSi1+\/j6wgBupigGuprgHUuWkMSMA0jdqVgZ88U\/o2ESJmpWVtf4YCpJoR6IdgAWE\/yoB6t1MGoc3rlIqBLDCwcvpy7xpXzv3O+9eUVRAD1TKAeGn1Lclqfezm9hIwTV79LcOFkjPs3DZQtD4UDZ5HRADKdCSlDMhjSwP1wNuQUgbenryDeuxeJnUbdkEMZImB2Yfvs8Wzk+tcOvcpiZh1pOTJsHu32dGjZqOjLfd6RRTrlmTLia9iQgmYKsiqpentE8NWTMRgf+nWqwImTSCENvKO0Jc0W1hPPq2N20jDNl4uZsMuiIGsMMBGc+H+tacv7ttFhM2Z9cLG65UmGVDZGeD0BVAm1S1JmMgWOk7AcFIAkjRjA5Xak+3qKf\/0D25d1x3xkmZf11AGMSAGSjJQ7lZRufqSg6uyKxlAFJ9PiGJdR9m7FDpKwCBQOD0A5J1u8tgA+XJ2r29Uilj5hR8Zs7\/96s321l0b4vQDb7626MlMo+b1cYjb80rFQJYZqNY3\/mUMSvWjHpRqozoxEDKgW5IhG9nNd5SAyS7NK55xO+mtL9topCsW\/SkGxEA9DPAv5eHX32PlMHf8gXqmUd8uYoBrSrck87HgEjAtXie9n6LFhFc1nRrnjYHhN9xjW979sbLY9LYP5i00+dsmBsrdKipX3ya3u3JaCZgWLjvH2Ch70rRpub2VRFq70FZNe28b9iePPUzJC2JADIiBtjNw7JjZ\/v1mp061xJXeZx6xpae+XnIuPr9ByUaqbAkDHSVgeNaDzRg0mj1+adqxsLBgaSg1J8eSfvriabI9ZWIIUUksYXvGSAPjeLtkPfakrZpyGheypV8j4kW86Bqo\/BpYXl42sDA\/n\/qZ22guF8+esP7b3lUWM4\/9WUv8aVR81Xye56ltRwkYiGczBuQbiQMHDti+fftiHDp0yCYnJ9dhamqq6JQodkAD0lq+kocIcTCOI83mdaTUe0regQ1QJq0Vzz777Dou0vhphQ2RyTq0Yq5WzqG41v99ayX\/tcylNat\/zU6ePGkXL1400lrWoJo+rNczW263s3t+1s6\/6QMlce5V92TmM69cjMQ1PT1d68d7pvsFAibTflbkXL0bcalJDh8+bEeOHIlx8OBBGx8fX4ctW7akDsHpS\/K+abLsHYkhhIsxbOQdlL1Pms3rSKlPptjCMaivFTt27FjHRRo\/rbCNjY1ZlvxpVMyKa\/3ft0Zx26xxtGb1r9n27dttcHDQRkdHm\/4Z08nrNTIyUuvHe6b7dZSA8U2ZjZm8M08eGyBfzu71Ybpnzx7bu3dvjJ07d9rQ0FAqwj6eT75PwO1pbwnFP4e3K5XStlR9so728ACSdbWWi3HRDvvw8HD8gdeOuZs5p+JK\/\/vWTM7rHVtr1pg1KxQKNhT9va53Pcr1r2u9iuwH5eZsRT1x9fX11frxnul+HSVgYJoNGpAPgQ2ENvLYAPlmgNMX3gaaNjZ2biel1VVqq1aI0J54QaVzqJ0YEANiQAyIgawx0HECJmsEF7tV5H6We6AXwUFbBAd5B+Wk3W3Yi4E2PkaxNrKLATGQKwbkrBjoSgYkYJq87Fv+p4\/Z6D\/9WlFQ7y4gLjzvaWgj7\/B60jQb9hC08TJ5BzbyYUpeEANiQAyIATGQZQYkYJq8OoVtN1o5NNkFDS8GmsuARhcDYkAMtIEBCZg2kK4pxYAYEANZZ6De5\/OyHp\/8yz8DEjBNWEO+d98NaAJ1tQypPmJADDSYAcTLCx+\/20gbPLSGEwMNY0ACpmFUmt1www3G163Dl975y+86MSVO4iXuBtKoocSAGGgjA3xz0r9c4Gnb3Nm92+zoUbPR0ba5oImzy4AETL1rE\/RnIw9feOcvvsti+hu\/8Rt277332ic\/+cn45Xy1+ki8AQXKigExkHMGOHUBhEFay1vD6SuIgWYzIAHTYIYRMf7Cu6ynt956a\/xivnr8JN4GU6jhxIAYaBMDK6cv966ZvdyrINY0VkEMVMFAvU0lYOplUP3FgBgQAx3CwOzD99ni2cl10aS9NXxdIxnEQIsZkIBpMeGaTgyIATGQRQY4fblw\/9rTF\/eTt4ZT7+XOSBVF3hmQgMn7Csp\/MSAGxEADGCh3q6hcfQNcWD\/EsWNm+\/ebnTq1vk6WrmdAAqbrLwERIAbEQDsYyNKcPKwLSvlEPSjVRnVioJUMSMC0km3NJQbEgBjIIAPcHhp+\/T1WDnPHH8ig93KpWxmQgOnWlVfcXc6AwhcDVxkYfsM9tuXdHyuLTW\/74NVOyomBNjMgAdPmBdD0YkAMiAExIAbEQPUMSMBUz5l6NIABDSEGxEDrGNCzK63jWjO1jgEJmNZxrZnEgBgQAy1nAPGSxd81wq+Wk6EJO4qBLhUwHbWGCkYMiAExkMoAD+f67xl5mtqwxUbESxZFVYtp0HR1MtBxAmbXrl0GkrxgA5Xak+1UFgNiQAzkjQGEAsBv0iz8rlFWRRUcCRUwkKEmHSVgECiPP\/64AfLOM3lsgHw5u9crFQNiQAzklYEVobD2zbpteRldgkCEFMBMmgVRhS9C\/hjoKAGTP\/rlsRgQA2Kg1xSjwgAAEABJREFUOQxk8XeNqhZVu3ebHT1qNjrqJCkVA6sMSMCsUqGMGBADYqAzGEAoZPF3jbIoqjpjxbszio4SMH6LiNtE5LtzSRW1GBADTWMgJwOXu1VUrr4ZYWZVVDUjVo3ZGgY6SsC4cEG8kG8khSdOnDDHwsKCCeJA14CugSxeAzxXAkp9\/lE\/+9ift\/RzrJxooj6LfHaCT6WuhTzXdZSAaeZCHDhwwPbt2xfj0KFDNjk5mWsgxqampnIdQ9oadHhcWq8c\/b1r17U49d1v2uIr31EWL3zr\/pqup1rieuZrnzZEU6nPaOppl\/b3uhW2WuJqhV\/1zkFc09PTpajPbZ0ETIVLd\/jwYTty5EiMgwcP2vj4eK4xNjZmO3bsyHUMaWuguPJ1XXbqenFttiu20bf+Pbv27\/zrstjxtz5S09\/\/WuLaWrgU\/1DkwMv+evyJS5r2w5Gbp79Xk0\/wXS9qiaveOVvRn7hGRkZi3jvtj44SMH7riNtH5H2xyGMD5MvZvT5M9+zZY3v37o2xc+dOGxoayjWGh4dtcHCwuhhyELPiytd12anrxedDp8ZWS1yb\/\/oB2\/S2D4Qfqak\/HLn1nf947WfS975nQz\/5kzYUnSDAaTNRS1zN9KdRYxNXX1\/fGu47pdBRAoZFQaAA8iGwgdBGHhsgL4gBMSAGxEBzGOAWEWB0Ur3\/BSaEehjIk4CpJ071FQNiQAyIgTYxwDeQzt+fvZfqtYkOTdsgBiRgGkSkhhEDYkAMiIF0BvT+l3ReWmftzJkkYDpzXRWVGBADYiATDHD6ksWX6mWCHDlRFwMSMHXRp85iQAyIATFQigHe71JPfam+qutuBiRgunv9Fb0YEAMNZoAHVBs8ZG6HgwtQKgDqQak2qhMDaQxIwKSxIpsYEAMdxEDrQmEjfuHjd5d9aVvrPGrvTNw+SnvfS9I2d\/yB9jqq2XPJgARMLpdNTosBMZA1Btisz9\/\/q7FbnsaFLv5j+A33pL7vZcu7P7bGvultH+xilhR6rQxIwNTKnPqJgQoZULPuYIDTF0C0pLNfv4+sIAbEQJMYaKmA4U241aBJMWtYMSAGxEBDGeClbMn3nMz90YcbOocGEwNiYC0DLRUwTM1bbysBbYVGMKAxxIAYaCYDnLbwTZvFs5Prpun\/4i+us8lQBQO7d5sdPWo2OlpFJzXtFgZaLmC6hVjFKQbEQOczED73khZt4TuftZ7pZ9OqZBMDYqBOBpouYEL\/OHkJy6Xy1bQtNY7qxIAYEAPNYoDTF1BqfE5nStWrTgyIgdoYaKmAcRcreQ7G2yoVA2JADGSRgZXTl7W\/75PmJwIHpNXJJgZKMKCqMgy0RcBwulIOZfxWtRgQA2KgrQwU+32fwtYbjfec9N\/2Llt85TvivN5z0tal0uQdykBbBEyHcqmwxIAY6BIGOH0p9vs+PMy76W0fsI13H7b5H\/5InG7K43tOsrCWx46Z7d9vdupUFryRDxljIBMCJnlLKWMcyR0xIAbEwBoGyj3XUq5+zWAqiAExUBMDbRcwiJfk7SRsNUWjTmJADHQKA5mNg+dZQCkHqddto1IMqU4M1M9A2wVM\/SFcHQHhE+JqjZnbQxv5YnbqBDEgBsRAkgFuH\/GMSzksPfX1ZFeVxYAYaCADHSVgwpOckCNEiteR9zryaXavV9rFDCh0MVCEgUp\/32f4h95XZASZxYAYaAQDHSVgGkGIxhADYkAMiAExIAayz0DbBQwnIJyEhMBWD3WMVe8Y9czfgL4aQgyIATEgBsSAGCjBQNsFDL4hNkJgE8SAGBADYkAMiAExUIyBdAFTrHWT7JyYJNGkqWoe9sSJE+ZYWFgwQRzoGtA1oGugudfA8vKygYX5eX3m1rHv1LzxZbxj2wUMwiU8ffF8rbz5eLX2L9bvwIEDtm\/fvhiHDh2yycnJXAMxNjU1lesY0tZAceXruuzU9eLa7NTYWhnXyZMn7eLFi0YKp81Eo+Jqpo+1jE1c09PTxba2XNvbLmDywt7hw4ftyJEjMQ4ePGjj4+O5xtjYmO3YsSPXMaStgeLK13XZqevFtdmpsbUyru1veYv1\/rf\/ZqO7dzf9s6qVcXF9tArENTIykpettio\/2y5gOHHh1KQqr6ts7HMwD3nvTh4bIO\/2tHTPnj22d+\/eGDt37rShoaFcY3h42AYHB3MdQ9oaKK58XZedul5cm+2Jrfnrr7iazzHXT6PAevX19aVta7m3tV3AOIOIiBBurzYtJkSwg+R42EDSrrIYEANiQAyIATGQXQbaLmAQLQiIJLJLmTwTA2KgGAOyiwExIAZaxUDbBUyrAtU8YkAMiAExIAbEQOcw0HYBw8kLpzCdQ6kiaR8DmlkMiIGQAX5UMiwrLwY6iYG2CxgXL6QhOolkxSIGxIAYaDUDiJcXPn63kbZ67obNd+yY2f79ZqdONWxIDdQ5DLRdwHACk4Y8UiyfxYAYEANZYGDxzKSdv\/9XY1c8jQv6Qwx0EAMtFzCcsnQQfwpFDIgBMZA5Bjh1AThGevHr95EVxEBWGajJr5YLGE5bEDGgJo\/VSQyIATEgBooysHL6cu+a+nO\/8\/41ZRXEQCcw0HIBA2mIGICIAdgEMSAGxIAYqJ+B2Yfvs8Wzk+sGOvcpiZh1pLhBaS4ZaIuAcaYQMQARA9yuVAyIATEgBqpngNOXC\/evPX3xUS4ibM6sFzZer1QM5I2BtgoYJwsRAxAxwO1KxYAYEANdwEDDQix3q6hcfcMc0UBioAUMZELAeJyIGCAR44woFQNiQAxUxgAP64JSrakHpdqoTgzkhYFMCRgnDRHjeaViQAw0mQEN3xEMcPto+PX3WDnMHX+gI+JVEGKg7QIm7bQlzaalEgNiQAyIgeIMDL\/hHtvy7o+Vxaa3fbD4IKoRAzlioO0ChtOWULCQT9pyxKdcrZ4B9RADYkAMiAExUDUDbRcwEixVr5k6iAExIAa6g4Hdu82OHjUbHe2OeBVlVQy0XcBU5W0zGmtMMSAGxIAYEANiIHcMtF3A+O0iT2HQT2XIC2JADIgBMSAGxED2GGi3R20XMBCAePGUPKAsiAExIAbEgBgQA2IgjYGWChhOVtKcSLNV0zbsTz8Q2shjA+RDYAOhTXkxIAbEgBjIOgPyr9sZaKmAaTbZCBFObwB5n488NkC+nN3rlYoBMSAGxEAbGTh2zGz\/frNTp9rohKbOKgMtFzAIiEpQL2GIlXrHUH8xIAbEQDEGZBcDYqC9DLRUwCAqqkEt1Lg4qqWv+ogBMSAGxEDlDOhnCSrnSi0bz0BLBUzj3V8\/ogskhMz6WlnEQKcwoDjEQHsZQLy88PG7jbS9nmj2bmWg4wRMsxbyxIkT5lhYWDBBHOga0DXQrddAz\/ln7fz9vxp\/3JI2i4fl5WUDC\/PzbfnMnX3sz9syb6P5jBeqA\/+QgKlwUQ8cOGD79u2LcejQIZucnMw1EGNTU1M1x5DV+BVXvq7LTl0v\/n50amzEde7Yn9jSU1+PPz05gTn5hX\/XlM+SkydP2sWLF40UTpsJ4go\/E5\/52qftxf\/wbiNt5rzNHpu4pqen47XqtD8kYCpc0cOHD9uRI0diHDx40MbHx3ONsbEx27FjR65jSFsDxZWv67JT14trs1Nju25k2bY99ntrPjn7v\/hLTfks2b59uw0ODtro6GhTxmedHOF6jQ4u2NAjn4xjJPU2eUyJa2RkJI6l0\/5ou4BJe1YlzbaW+PQSz7\/QF5D3VuSxAfLl7F4fpnv27LG9e\/fG2Llzpw0NDeUaw8PD8QdD3uNI+q+48nVddup6cV12amyF73zG+mefDz8e4\/yl\/+\/DTflMLBQKNhR9XsFpMxGuV+8zj6yeMHHStHzs09bMuZs5NnH19fXFa9Rpf7RdwDSaUAQKSI6LDVRqT7ZTWQyIATHQ7Qwsnpm0C\/ffm0rDxYfvM+pTK3NkJIbziRjP\/c77cxRBGVc7qLptAobTEACXpCHShAbtBDEgBsRArQzwrEatfdVvhYFyG3m5+pVRsv3nLELs7OQ6J899SiJmHSltNrRNwCBSAPGThsAmiAExIAYaxQDiRV\/5rY9NOASlRqEelGhTXdXu3WZHj5qNjlbXr8bWfLvq0p\/8emrvTjlhSg0up8a2CRjn6\/HHH\/esUjEgBsRAwxlYuSVw9Su\/DZ+gSwaEx+HX32P9t73LFl\/5DiOfhrnjD+SWER5GLuV8J5wwlYovb3VtFzAQFt4+8jx2QQyIATFQLwOcCADGuXz8q3bx6\/eRFapkYPgN99iWd3\/MNt592OZ\/+CNxSjmJTW\/7YJUjZ6M5D+6CUt5wHYFSbVTXOgbaLmAQLJzCJNE6CjSTGBADncoApwZ6ILNTV7excV069UTJkyU\/bcrzCVNjGWv\/aG0XMO2nQB6IgZYxoImKMNCsf9XqgcwihMu8joGB299V8mTJT5ryesK0LuAOMEjAdMAiKgQxkGcGOLbnjaeNFjGcvnT6V37zvO7yXQzUy0DbBQy3jriNVG8g6l8BA2oiBjLGQM\/0s9b39d+IveI3deJMg\/4o98BlufoGuaFh6mHg2DGz\/fvNTp2qZxT17VAG2iJgECwh4DYsk8cmiAEx0NkM8JZTTmCIkhOYRj1gy1iAcYuBelCsXnYxIAayzUArBcwqE5y6lMNqY2XEgBjoSAa4xdOsB2wZ2x+6LJXqgcyOvLQUVJcw0BYBE3KbdtqSZgv7KC8GxED+GWjmA7b+lV9\/8LJYqgcy838ddUcEijKNgbYLGE5iQsFCPmlLc1w2MSAG8ssAJyR6wDa\/6yfPxUAWGGi7gJFgycJlIB\/EQGsZKPcAbbn61nqr2cSAGMgiA20XMFkkRT6JATHQPAZ4cBaUmoF6UKqN6sSAGOhuBtouYPx2kacsh5\/KkBdKM6AP+dL8qDZ7DHD7yB+s7S\/xuzpXH7DNXgzySAyIgfYz0HYBAwWIF0\/JA8pCaQYQLy98\/G4jLd1StWIgOwyED9iW+l0dPWCbnTWTJ2Igiwy0RcBwwgIghDQN1AnFGeBfsf7iL0+Lt1ZNPQyorxgQA2JADGSPgbYIGE5YAHSQpoG6apEUQmF\/rwtt5IvZqcsyOHUB+EjaqBeAMZ4gBsSAGBADYiDrDLRFwDSTlFAM+TyIFLeTL2f3+myk671YOX25d02FvrWxhg4VxIAY6AQGdu82O3rUbHS0E6JRDA1mIBMCBlEBiM1T8kI6A818AVj6jLKKATEgBsSAGMgWA2UFTLPdRbBwOuLzkMfm5WpT+oJq++WlPacvegFYXlZLfooBMSAGxECzGGi7gGl0YAgg0KkiptytonL1jeZb44kBMdAZDJy7uGigM6LJRBRyoskMdJSAQbg0i69LTz9tl556Ksby1JQVw8LCgiVRrG2aPdmXsrdbOPYXtnDsK9Y7u1QUPNA7+9ifr\/HB+4dp7\/PPGwht5JkvCeyVItmXcqV9aUf7JLBXimRfypX2pR3tk8BeKZJ9KVfal3a0TwI7awXIl5Zpe60AABAASURBVEKyL+VS7ZN1tE8i2aZUOdmXcqn2xARoQ9s0UFcJ6unL+Gn9sVFXCWibhMdWa3\/Gq6QvbWibBPZK8NA3nrRf+bNTMX7u88\/aF79\/fvUzJNmfmEDSnpybcrJNqTLt01CqT1hXT1\/GSeuPjbpKQNskKunnbZJ9vez15VJvH6b0Ya2atS+2e9yOEjDNPHV5+kd+xB645ZYY37vzTrv4nvekYnJy0pIo1jbNnuxL2dvN\/8z\/Ztd8ZaAkFl\/5DnvhW\/ev8cH7h+nl977XNr3\/\/UYa2pkvibC+XD7Zl3K5PmE97ZMI68vlT5w4YVORwAzHKNcnrA\/7eT6sL5f3PmFark9YH\/bzPPWsU9p6URfC+4RpWF8uH\/bzfLk+Yb33CdOwPpkP4wr7hPlkn2LlsI\/ni7VNs3ufZJrWNs2W7Me1WMma+VjJ\/l72+nKpt19No8+icn2of\/6e99iGv\/\/TNjMzs4r\/+t+fs9976Kn4c4Q2IcI1C+3hvJ4P68vlvU+YPvfHf2xLu3fbpZ\/8ydTP23DMsJ\/nw\/pyedYr+dnBOOX6eT1tk\/C6StJkXy9X0pc23j5MsbNeg3\/wB+3WGk2Zv+0ChlMTFx6kAFtToq1j0NFPfMJu\/9znYtzw279tg\/fem4rx8XFLoljbNHuyL2VvN\/Dv\/5P1f\/LTJXHt3\/nXtuNvfWSND94\/THt++Zdt5iMfsb7Dh9fEwXxJhP3K5ZN9KZfrE9bTPomwvlx+bGzMduzYUTb+YuMk56ZcrG2anfZJpLUrZkv2pUzbYutFXQjaJxHWl8sn+1Iu1yesp30SYX0yH8aV7OflZJ9iZW8fpsXaptnDfmE+rW2aLexDnmsx7e9YWl9s9EkDdZWglr4Xf\/Gw3feen7Mv\/czP28jIiA0PD8cgf2x6OP57lJw7XLOwrpb5y\/Xfvn279Ub\/cBz4+Z9f8zkV9vN8vfOzXv7ZsW32iTh2xvTxy6W0TaJcn7A+2dfLYZtSeW8fprRnvebvuKOO3S+7XdsuYKAGwRICWy1gDAQQIO9jkMcGyJeze32YbokugK1XMPLX\/poVbr01FUNDQ5ZEsbZp9mRfymntitlon0Rq29tus4VXvWpdDMm+lFP7ZzR+PoAHBwfXrEGe\/IfvJGL\/i6xXXBesRbIv5WSbUmXaJ1GqfbIu6Lu6Bsk2a8pBXGl9sa1pH8SatNM2iWSbUuVkXy+X6hPWeXtPuRbT\/o6FfcK890umYZtS+WQ\/yqXae92pXbcYKBQK1tfXF4M8uLTcv+4zohCsmY9BynxJYK8Uyb5e7tm82Ziz3DjePkzL9QnrWS8+O3qfecRmf\/N\/NlLGCtuUytM2iVLtk3XJvl5OtitW9vZhGreN1msp+kdduJ91Sr7tAgZREaJeYhEoIDkONlCpPdlOZTEgBsRApzGwZbhQNCTqQNEGHVjRc\/5Z8zebe9qBYXZMSG0XMIiKEC5mOoZhBdIeBjSrGBADFTHw1l0bUtvdPj6Uau9kI6cuS099PQ6RL0ToDecxFZn9o+0Cxplx4eJixu1KxYAYEAN5Z4CvJ4O0OLCDtLpW2N76so0WihhOXShjb8X8WZmjZ\/pZ63voN9a4o9dSrKEjc4W2C5gOFS6ZW2g5JAbEQHsY+NLxC3bvX5yO8c++8JxRdk\/IF6vzNq1IESu\/8CNj9oE3XxuDcivmrXYOTkWq7VNp+8vf+gPrOT+1rvm5T71\/nU2GbDDQdgHjJy4uZLJBi7wQA2JADNTPwF+dWbYvP3lxzUBfenwmFjGPnLxo5MNKyoia0NbKPKcvrZyvmrkQLy98\/G4jraZfJW31hvNKWGpVm8rnabuAcVclZJwJpWJADHQCA9OXl+0LTy2lhvK5716wP3x0OrUOEZNa0cVGBIY\/VOtpI+kod6uoXH0jfdFYlTPQdgHjJy+eupCpPAS1FANiIG8MNONf0XnjYG5huajL7XwmpqhTbazgegG4QNrIh2sZDzA2SAP1IK1OtvYx0HYB44LF0\/ZRoZnFgBhoBQNsBM26FdAK\/yudY\/NAT9GmY5v6bLAvvZ7bOKBo526q2L3bFn\/r39r5b\/2nNVE38kSE053h199j\/be9y3iTOfk0zB1\/YI0PKrSfgbYLmPZTIA\/EgBhoFQNsFn4LwNNWzd2OefZcly5S+Ioy3\/RZ75MZdWn2brXNPnyfLZ6dXBd+ox6uHX7DPbbl3R+zjXcftvkf\/kicUk5i09s+uM4HGdrLgARMe\/nX7GKgqxjg9AUQNOns1+8j23HgFhDPwOwZ77U7dw6vxsfJCsKFb\/nECN7BEtatdujyDIL3wv33prJwEWFzZr2wSW0sY0cyIAHTkcuqoMRAbQw0sxeb0fnEZjT3Rx9u5pRtGZtvEfHV6F974Kz9+iOL1lsoWLGvKCNiitW1xfmMTVruVlG5+oyFI3cazIAETIMJ1XBiQAykM1DsVkD\/F38xvUMOralfjT5+If7aNCcsxUIqVVesT6fbOaEDpeKkHpRqo7rOZaDtAoZvH3UuvYqsOgbUulMZ4PSl2K2Awnc+a7wFtZGxcwsHNHLMcmMxX\/jV6OXlq98yasZXo5kPlPMrr\/VcMxuvvcN2fGnQNt5yt6U9WItND9fmdYXr97vtAqb+EDSCGBADWWeg3FF\/ufpq4vNbONzGSb75tppxGt22kWIjqzHWwxn8AB+Dh2s3\/dhHrG\/i1bbpb3wkftA2+WAtZT1c64x1X9p2AcPXp7NyCtN9y6+IxUDzGeCIH5SaiXpQqk0ldam3cK68+baS\/vW0KXUbiDpQz\/jet50xug+NTvMsyBpx3Taaz24Zr+0CxsULaYhuWQDFKQY6nQFuBXDUn4b+4N0b9d4K4F\/v4S2ckNdm3MIJxyfP\/G+8aYTsOjTqq9HM0c4Y1wXWAEOeBRnipRveaVTBMrelSdsFDCcwaWgLG5pUDIiBhjPArQCO+tMQvnuj2bcC2PwbHtyVAf0E4YGnZu3k9HyMnp4e2zxgxjeNwJWmTU2aGWMzHMffvAoyhLm\/y8jTZnCkMYsz0HYBg2vhyYvnsQtiQAyIgUoZKHWLhjpQ6VjVtEueIExs7jfw6h0FO\/jqwpr3wBQbl40cFKt3e6kYqAPeNi1lDpBWl0XbuUuLlbnVhlacvgCmJm3kzxswplCegbYLGAQLJzC4SgrIC2JADIiBahngJXFpfRp1Cyc5NmKg2AnCo89Xtvn66U2lDx3XGmOpeYgDJONrdrmc4Now0PYtKpWCldOXtS\/Ya+SD6KmTyriOgWxeHevcrM6AKEr2wAYqtSfbqSwGxED2GeBWTbjBs0FSxt5E74sOPX25aFVckTy9wcjzOogN8mkgFmLyukpiLDUPcyGeQKlvbSFwgM8bpthBaKs0H8biffw23L9\/8Iw99vycPTQ561WZSIu906hRP2+QiSBz4ETHCZhiIoWTHRDWk8cGyOdgveSiGBADZRhgg2\/V220RD8Xc2TRg8TMwxerZ8Dm9mVtYtrmFpTXNEDFrDIlCNTH6PIkh4uLvHpu25FyUETVxgyt\/UEbggF\/40gv24LNX\/Q3rSgmgK0OtS4glFDHn51bG5jacN07zyetanXL6UuydRvp5g9auRmYEjIsIhAT51tKg2cRAjhmQ66kMlBIXqR1qNIabbzjErWORggkNKXlOGo5NXbJjU3P28ImL8cO\/3gzh4flkSh2oJsa5WChdfbke5SfPXo7E01Ub88xFYupz371ANkba6c2DU8v25ScvWlpdLWIDEYPo\/Luv32qbBnvjZ4jiyYM\/GDcoti1b7lZRufq2Od6BE7ddwIRihTzoQJ4VkhgQAx3KAJtvKGIQFZSxlwr5iUg8nJxeWNOEMqKGMcCayiuFak88GIcxj8VC6ZI9GN2OmXxxPh5tsNBjg309cZ4\/VtrNRYLqkv3jz07Z57573jgloi6Jz5eoSxMbCC6QHCcsbx0qhMV1+XL913VosIGHdUGpYakHpdqorjEM9DZmmOpG4ZSlHKobcaU1Y0oArXDRwj81lRjIBQNsfqAZziJWOEH4wJuvNUC51Dz4gTCY2Ny3rhkipthDx7WceNDHJ5m5vGRnZhft25GY+drTs7YYHL6cnlmIToBWBJULmy8dn4lsK2LHxwjTuehUJyyHeWL08peOXzBuP4FSt5kQW96H9LmXvsr+80d\/22a2XGvUAeztAreP0t5nlLTV+06jdsWXt3nbImAQGeWQNSJPnDhhjoWFBRPEga6B\/FwDX\/z+efuVPzsV4+c+\/6xRbsb6bexfXvfZcGZ2PhIN82vsS8tLtrS0ZNdtLMTgd5NAf+9yXN492r+mPb4yzu8fOxf3o2+IYvF4H+bZ0G82O7\/yfElvfOiybDs2FOzEucvRbaQle+LMZVu+8v+tI73xPPjzTHRaE86Fn2DbkBn1YZ3nN\/Ytm3PxzROzMd9eR4q\/X3js3LoYifPOl47Ec9MuxO4dfant6dMq9N\/+LuPdReUw\/EPva7uvISdZ208b5U9vowZq2ziJiTmFweQp+UbgwIEDtm\/fvhiHDh2yycnJXAMxNjU1lesY0tZAcbX+unz0+KSBtPUoZ2vFet3\/l0\/bf\/3vz9nMzMwqKP\/eQ0815PondpCMldg+\/52z9ktfOGEf\/dxT9qFPP2k+54vPnVj15ZrCnL1yy6Lt2rSCG4fn7Pzpkym+Xe0TxuL5NB8mJ1f6nJ2esXORkNoysGyb+pdscyS0BnqWbGj5ks3NXbILF2biDbdnccG29S\/YNb1zq\/5tG1gw+vs8pLOzs3bT4Ky9ZtNsXJesf8ngTOw\/Pv32QydXx6Kv4zOPno7bJHnbVTgdj+vtCvMzcfnlA2dT2yf711pmvTr1M3F6eroR22Dmxmi7gEFopKEWpvxUh77kSRuFw4cP25EjR2IcPHjQxsfHc42xsTHbsWNHrmNIWwPF1drr8juzm+y+JwZjfOKxQaOcti7FbM1er6Eto\/aV54esMDAcY3h42MDIyIgdmx6u+\/on3mLxny5ca9+9dM3qfD7nd+e2xPO+\/Zbths2xZdNIXL7j5vS\/l6+4aTyupz0xhJjYtsmoT\/KMbaV9xEFfwQoRBvr7rK+vz0YG+405d167wX7urnG77foNEUbspu0jsc+MT9\/bbthsf\/vWHatzj20ZMU5J9t96nV1zzTV2qWfQHj9fsO+cK9js8oD92Gt22I+\/7nqD+y3br\/ZjLMYE5AFtkj5Tpv8vv\/MG+\/Bd10e4IR4PezPBtTh2+US8Ns2cp9VjExdcp+2Febf1tjsAhEYI\/KFM2igwnosk8j4u+TS714fpnj17bO\/evTF27txpQ0NDuQYfIoODg7mOIW0NFFfrrsu\/OrNsXz25aIVCYRWUv\/rMQsXXVbPXazj6e\/rczJL9j+fnY3xrat5OzS6v+ntpub9iX5PXW6n4Gfezxy+vzhNy9JXJy\/GcP\/rKrXbXD2xebbN940Bcvuvma+L65HyUvT0CJMTrb9xQsg9ipben1xw9PT22Y2NfPDfzjm\/dYO9sknepAAAQAElEQVR85eZY2ITj4jdj49Mvvn3CPnTnmH3wjh32xuv7zOO\/\/poBe8ONI\/ba8WEb2zwYj8k18PGHL9j\/+8iMPXxyzk5eWIrtPjbj+rzEVQyjm4eLxlWsT632DWe+Y5s++49s4LljLZuzVl+r6cffMXgP97NOyfdmLRAXFfX4xRjJ\/thApfZkO5XFgBi4ygAPaPIQ6lXL1VzaN1Cu1rY2V+s3fcp5WW\/89GcOHvat5uFf2vMNJ\/oCHmqljJ1yGqijjT8wzAO65Cc298fN\/YFhbxcboz\/SxsYWVRkv6Pujv7r6VWts\/m2m8N0yfKvp0vyy8dDwlx+fWfNA8O3jQ3QrjWPHzPbvNzt1qnS7Omt5ONd\/z8jTOodU9xYwkDkB04KYNYUYEANNZsA36CZPU3J4fEBkTVT5TZ+SgzagEhEAwqGS5bAumUdoVCN66E+fT\/zEDfazb9puu8eH4vesMOftE8MGaANoV+3Y9HPwrSR\/t4x\/q4mfAxjp740fIOYbVjxIjKBiLu\/X7pSvPQP8INXvGsFE9iEBk\/01kodiIHMMsPkVc4o6UKy+1faJ6KRhIhAxA4WeaAPvs3DjrtanUvFRB9ikGffy4rKxsZMHfuJBvh4wR7X9337zJnOBgh98xTrtq83lxt48UHxmTnjMlu3Js\/OrjRAxOzb02St2DBpiJkviZeX05d5VX8noZXSwkH30tttFfwYlTNNu9bTbT80vBsTAWgZ8g15rNWNjTNraUQ434YlIxLz+hmHbfd2gvTY6gbhlbCh+r4hV+L\/nLiwYCJuXi\/\/NLxm0oT6zY1NzES7ZsWcvZWbz5taa3+pDXAHKvK8ljLFU\/s6dw+uquY20fUNhnR0Dwoa37JLndIw0C9DvGmVhFWrzoe0CBrGSRG2hqJcYyBMD+feVf0WHmziCgTL2rESHP6Evg30rH3nViKz\/\/Mg5+7u\/eyLGO3\/zSaPMmMQZjp+M\/9vPL9ilBbMfvH4oEk4RIuHE7ZNqRALzNBqIB26tMS7PqBybisRVhIdPXLT\/\/K1zmFNBP+CVYfwIIOzw8Z7bthg8Ly4vG8AOXNjAE8BWL7jdU88YnL7od43qYbC9fVf+NrfXB+P0xV0I825TKgbEQDYZYBPzWxKVvIG21VHgH5uqz8vGSRm720qlf\/z9C+s2dTb5UMSkxc9G7yKB8TmZIAWcdJDWCsYGtfb3fqeiUyX\/SQG38YwKPx\/gZU8RXdxqAh\/90zOrP+YIj\/C52u7xmTjLbSIe3uWtv2dmF6yvl9t2\/XFdNeIx7lDkD8TLCx+\/20iLNClrLnerqFx92QnUoKkMtF3AIFg4gfEoyWPzstLmMKBRxUAjGUAYNHK8Ro7FJpsmMsrN8Vy0wd\/756dTmyFivKIWMVFLH+YLhUSpV\/LT1sFcwMusFcLlG89ctDOzi\/b8zILxEwPUc5vngadmya6C52SSoiv5Y46hQONbSN9\/Yc7u3LXBXnPdkG0b6bOFpeX4IV7EDuuxOniNGU5O\/NtCnlYrZGgPSrlAPSjVRnXtY6DtAqZ9oWtmMSAGuokBNu4wXjZ1ENqqySNwigmK5FzhuNSB0FZJPk1IICzwoVh\/6jg1AS54GCfZnltbiBi\/zeO8kIYnSWG\/tB9z5FbSk8GPVN54Tb+tPHs01NDnfxAVAH9Iz33q\/VbtaQwiKPwNo\/7b3mWLr3yHhTby+l0jWM4m2iRgskmGvBIDYqA7GEjb2JORj23sS5pWy9Tx\/AgCYtUYZSgzdpQ1ThtIk6jlFkopIcGcyTkoI1SSdZ\/77gX7N199wRAW3OahHSj08KcZDzsjrsCKpfSfCJZiLcI6P6EhjmLtK7UjPM7fv\/ZbQxcfvi\/u7qcxcaHMH8NvuMe2vPtjq+D3jeZ\/+CPxbx2F9k1v+2CZkVTdLgYkYNrFvOYVA2KgLQykbexs9C48Qqd4IDUse55ThWInE4xFO76FtOe6K8ogMiAKEDWNuIUSDWdzC0sRlslaUhhQTvNvaXnZuH1Epx+4dsD4avO2kUJ8m4evOs8tLK\/5Fhk+0zYNiDgXJl7vZW5Fed7rGAt4uda02LeGGI\/TmI5\/hwuBCjEDbRcw\/swLz704sMXe6Q8xIAbEQAMZKLaxM4ULD\/KO99y+xUIRw6ZNGXibtJR5sO8Z77V\/\/sM7jAecQa3iJbnxc\/pzLPh6NqKM+UqBPo8+Nxc\/9\/Lg5MpzLhOb+6zQsyKyiO3tN2+0pI+IrrRxb5sYtrQ6xvRbUWG\/Wk6ewv7kOX0p9q0h6oEevIWF7kDbBQw0I1hCYBPEgBiongE2TlB9z87sAReg0ujS2iJiPvN3d9q\/eMd1MSgnBUU4PnUgaQvLteRdLPgbbn0MxALiKzxBSs4f9uFdLIgWvnHEGJwm7b5uyN77ui2WFC\/UY\/O5zcw2DZhxssR7YJJ1zIu4A\/QF2OhPW8pVYfdus6NHzUZH426VihOeiYk76I+OZiATAsZPXmCaPKkgBsRAdQywgfGwJvAHNqsbobNap\/HBZlosSq9LEzF8bfqffHZqzbtg2JSTY3EL5qVbox0+UcGYIGGuqogA4O3BT155wy23aTjtmNjcH4+DiIkzV\/5w\/\/CJPryTBezaNmAT0ckLzRAxxJ128kK9g7n9m1z\/8I3bjJOltDo\/ZQrbu83b15pyewhU0p9nYjitqaSt2uSXgbYLGAQLpy9OIXlsXlYqBsRAeQa4hZDcwCiziZfvnaMWFbpaig\/f2JNDITAQfwAByPtQsBV7FwybfzjW6ZlFe2F2wZib\/l9+8mI8BWvAmAA75biihj+Yz09M\/DeNwmHw18uICNpT5htGL15cNN7Ngt\/YfJyf\/sGta05eGAPQhhSQB4gd0jSk1aXZ0vpWYkOQ8K0gR7k+lZ7WlBtH9dlloO0CJrvUyDMxkA8G2GDSHtjEe0QMaTehHB\/hxg4vbLKAvIPnRX79Ky\/YP\/ijk\/bhz02tvifF60l5FwxjcTKBULh2QyE62Vg5DaH+zyIB86nHlsyFDDbAmnzp+AWyVcP9TD4gy0DUAfIO\/Hv3rdfYUH\/P6oO61CFiiHFsU5+FffALoQV+5vdP2D\/6zLNGvl7hxZz1IvzW0Mgb7ik7HKc1INkwzZZso3I+GJCAycc6yctsMJBLL9jQc+l4CaeJCZRoUrSKfmzsCA9ub3ACgY1bLYCTFDZ4BuAlb6T+nhTyIXgXDH0RJaGd\/OVFsz95eonsOqS1X9eoiAGxlFaV9pAsviFu+dp0sg8xhn04OXK\/nAPaIHToSx0Ch3wzgK8hSs2RPI3xU5lkmnyHC+Kl2vfFlPJDde1lQAKmvfxrdjFQNwPhv6CTg1EHkvY8l9lEORUAaScDpeKlDnj8nmeTPjZ1yb717EX7+onZ1RMXXoG\/vPJN5fhNst6PlG\/tAPKlMJ+uYdZ99bnUGGEd4isUMcRAmedjEADelvzc4orzE5v7o9OhPq8yf36GPhhpi9Ahj4h78uxlsjEQMXEm+gMREyU1\/cccINkZG7frWE9OfA58ajI++WFtH\/rsQ2b795udOrWmW3gaE76zJZkP3+GC6PH3xHi6ZlAVcsdA2wVM+MwLz74AbLljshUOaw4xUIQBNrC0qvBf2Gn1ebOFpwTuO5sqosbLpNXw8US0WYebNP39xIWNnvelYAM8BEsK7nr5RhJDQMSZxB8DBbP+XouRqIr7FOuXbJtWRsT4CRKnSLRBAAA2\/v\/w0Jn41g8vreNHGhFoiBh\/7oXnZ24ZG4r9sAr+h6jxZk+\/uGDTV\/WNm4umoUBx\/3y9SP\/p558zbtf9xZMz9r3TKwOzHvj89clZOz2zUHTsaio4fQH0IdX7YmAi3+jNgvsIlhD1+IQAAskxsIFK7cl2KouBLDPAhhZu2myOlLFn2e9qfGMj9FOCZD9EDDbaAOImfmygGB+0ZcyJK9\/K4evFtAeIGL6i\/APXDtrLtw9Yocci9BinLnxNmK9T0w6Ec1F27Bnv8eyaNBSW+ADWNKiwQFxJUXd6ZtGICQHAMMTmgoCyPz8T+sA41AGvJw8GosDdxti\/9ci0\/cdHF+2ff\/F5Q4DQphiod4HiQoq2rNf\/8+AZ483AnPYgDM\/PLcWnXDxwTBt8Jn1hNroXR6ZGIFZWTl\/uXTOCHvJdQ0cuC9UImIYFiJAoh1omY0wXQuR9DPLV2L2fUjGQJwbYtMN\/lVPOk\/9pvrKxg7S6pI1Nm3\/hA04hqK+Uj4ngFguv2O+NdAfp9pE+hjFEzC+\/\/Tr7zZ+8IUYoXvCPWzGhiEEQvPnGAXvvLQXjfSnxINEf2Gnna8MGj78AnylHzSr6j3l5Boe4vQMnJQgCyi4APDbK1FMX+kCZsd540wjZGBNXBB0FHk4mRbxcXlx7PwwhUsxnhJULFPoDfEBY4cen\/8c0pnVAOLrRb4HNX7kV5vZKU8QLz7zw0wOLZyfXddP7YtZRkitDWwSMi4lSaa5YlLNiIEMMsEniDpsSIJ9HsDGysQM2dzbEYnHwr\/dkvW+uzkda37BuIhIx3GLZ+5IR48Vu24YLxskDbXzD5\/TFgv+FPjIf7bilA37wxg3xrRbESpqQwl\/6BMMZZcYMbWl52sALv5bNW3X95wGSbREK2IhtIhIll68IgXAeH4tfoUZcgImIi1vGBuPnZsgzxuVIvJBf9oeCMEZgrChZ8x\/X3YqwWnkGJ6xExIRl8oUrbwMmDziR4fYd6C\/0GMBeDVZOXX417sJ7YeJM4g\/stEuYm1DUkM1goC0CphmBMCaCiFQQA93OgG9KbHJs\/pRbzQmbGKhl3mKbe9pYbNLn59JvM6RtrskxEB2hDdHCRv2zb9pe8icAivkY249fsF974OyaWy0IIZ8HXlY2eLdcTcv5HI\/\/+Ezc4YXZhfinAb49dcm+HNkoxxXRH2z+xBJljdOTF2YWbdPg1Y985uE2DiltAHEDTpR+5Z3j9omfuGGVA+y0SQPxpNkH+67Ol6x3\/\/gqN4KFEy\/aRHolvlXH7TvKmwOfKVcKTl9Aufa6lVSOoezWF7+6Wugzt3hC1DO1jyMxUw+L6ptnBsINzuNgk2qliGEuxBOoVkCxGRbb3IknFByIAk5MatlcGQtwQpIckzJ2xqdNEqV8\/N1j0\/FJStinWv4ZP+zveezODaKE0wzf+Ln1QhkxAFwAIPC4reRlHwt7sds4XEPeDg6Al5MpdSC0h+WJ6OQnrHPh8paXbTBOe547vxC\/YA\/\/abd5iPfp9BkPGYNrN6zcxqOuUnCqwm2jStojckAlbdUmWwy0XcAgOBAbIbDVSpOPU88YaXOfOHHCHAsLCyaIgyxeA2dm5+33j52zpaWldfji98+35Lr95olZY67QB8pfeOxcRfMvLa\/3PRxr92i\/\/bO3bref3bslxv5XjKyL1dtv7Fu2jf3LZee946Yh+4dv2mYHX7cyJuVS61vMx7mFJXvizFy0IS\/GPnG7BeAPHPiY+IQtDaV89nl9nmVbtpGBHhvp74k\/tjiJQuRsimzPvDhvoL93RZGoAwAAEABJREFU2a7bWIgRzmdRX3y7NL\/ia1hH\/vT5uTW83fnSFZ7pQ71j946+Ne08Rm+\/Mnev0Q\/cdE2v3fGSQbvjphGbW1i2xaUohsj\/iU0Fe\/XogH3ozVvtX7xtR7y2b4nmpM\/C\/HzqHD5XMp19+D5Le+ZledN11n\/bu9Zh5rE\/q2r85HxZL8cXRwf+0XYB00hOGy1aQt8OHDhg+\/bti3Ho0CGbnJzMNRBjU1NTuY4hbQ0U1wmbmZkpikePN\/e6ZfzffuhkYv4Vfz7z6Ol111vaer34XPEYCvMzdv70yXgcT7kOXrNpNnXOlwzOxG1pUwz4fORrT9lHP\/eU\/asvT9qHPv2k\/d5DT5XsV8zHCxdmrGdpweYvrfgzO7uS+powl\/uR9Pns9IyBpM\/0AfTzeZkn3jTnF2whwkDPkiF8SDdHgm1b\/4Lt2rRoQ8uXjHmuKcyt4+fyxbW+uo+kIc\/MC3YVTsdjUX\/x4kUrLMzG5ZcPnF3lCj9Bsv01hcv210YX7aduXrL3vXbBRu2s\/eqfPmNTL16ypcUFuxzFsLGwYFv7LttnouvE1\/bkyZPGXKSMWQlO\/I+H7ML994Yf36v5nvNTduG1P2Xn3\/SBNTj3qnvif6B26mfi9HT6A9OrxOQ001ECpplrcPjwYTty5EiMgwcP2vj4eK4xNjZmO3bsyHUMaWvQ7XG94qZxGxkZScXEtk1GfRpvjbKNjo7Gcw8PD1sI92loy+iaa67Yer39lu3xON7P0ztuTr9mf\/x119uPvWbHah9ipYy9VGzfmd1k\/\/bbBfsv3+2175wr2LmF\/tjvY9PD9t25LWt8TY6T5uOWTSM2vmUo9oP4h4aG4vHwH59C\/vENH6lj3hOzfXapZ9CYG7+Yj\/S+JwYNfOKxQaPMvMzT19dnjp7egi319NpAf3QaYr02OVOwx8+v4PMn+ow+zJPEj7zimtjXpD3JM+sG8Pn\/vGvU\/tfbh+0fv3XcKOMnwDf8BO4r9b\/8zhvsw3ddH+EGu+f118ecnu25xs5cvuo\/flN+cXEg9mfoynWyfft2GxwcNK4r5qgEw1\/+lyW3AurTxil2Laa1zZONuFjfkqTktLKjBAy3jziFAeR9TchjA+TL2b0+TPfs2WN79+6NsXPnTuODKc\/gw5UPhjzHkOZ7Wlxp7fJmqyauu35gsxUKhXV4\/Y0bmn7djm\/dEM\/rG6un+LN944BRH3JfLK4ffeVWC+OgL+W7br6maAzU\/eLbJ+xDd47Zh94yZpTDuZL5vzqzbH\/69IJNTi9ZT09PjOdmlu3U7HIcw1cmLxedi7Hw8fU3brSF5d64vfv4d27fGtuWevpiO7GDNP7x8e7XbrXRTYN268SwXX\/NQNznqycX7T\/+5ayR0tdBeaC\/P+bm+mv6Y5+H+nptbFO\/bRgoGF87XlpeiaWnZyUlpuXevriPj+O+vv+O0VQ7cV1a7o\/j\/+ozC\/bxhy\/E+KU\/f9Eees5s+4aVOngAcIlvPj4pZfpSP7p5OB6LPOP+yVPzse89PT1r0qkLS4Zv4XXCWEORIKZvOfQ+84gtPfV1K\/U\/6mmXHKvYtZhsl7cycfH3sBQnea3rbbfjCAqERQhstfpFX5Dsjw1Uak+2U1kM5IUBHj7lIVT3lwcqKWN3WzNT5kobP3xxWlp90oa\/aV8\/TrZLlok3aUuWeU7EH4ZN1vEgrNto5\/lkyoPKPOzKN314loP48Jl2L8wu2Lefm7Nvn162MxeXDE68jnoH4+MHY7iNlPGKPWDLA8GM9YmfuMH4phRv1X3ptgG62eKSRUJm7cc6D83yFWn6pPGZtDMQD1+Dv\/+Hz9gnHzmHaRX8SOWDz0YTXbF4DFeKaxJ8XWMICsmHe73qltFBz5rt3m129KhFRzBXbSVyPLyb\/D2ktHLyN5JKDKmqDDOw9kpvk6MIixBtcqNJ02pYMdB6BpKbEuVWecFcbNg+H4KCMna3VZPSv5r2lbTlpAKRkBQO3pc65gVuC1OES7g5Mw5l\/1ryxOZ+u318wG7e2mPbhmv\/mMWPcF7PIxrIv\/3mTeaiBDGzYWD9XP7tI+9TLCbsYVxPnb1s33jmovlXtPnGEHPyUO2DU8tkK4LP642ZhzwcTQTfUEJo8e4ZYqK+FtTyG0m1zKM+2WBg\/dXeAr\/C05Zi+Ra4oSnEQK4Y4PdnkptBuQB8syjXrtH1iBXfWD\/w5muNcqPmgANQ63icnPAbQfx4I6+37+vtWTMUGymChBOVNRVRgXmfu7Bgn\/rLFy0pLuYWlix5ajJQiDpF\/yFuomTdf8XWh\/nxgw5zC2vFgvfBF+oBNjb+pCCgPBGJKeoBbUMwBsBGymkQeb6iPRXFSR7wFWdOplzEYJu+vOJX2rjUA+oA+RAIWsr4xssDeXHgzTsG7U03bcAsiIEVBsr82RYBw2mL+0U+DV6vVAyIAbO\/eHoufina\/\/3AGav2vSrt5C9t86rHH8QHtzZALTyEJwwTV\/71v7C0bC5i\/P0pbLBJ0eVz\/5PPTdmfHL9gX3t61hBA4aZObAgOcHlxZYPHBhAIpEkwl9voByhzcoLIAuE8jEP8IMnBe27bYi4IuLU0EYkXxkoTYx6Pj\/O1yVmaxsKM98YUenqMl+4CKuAGEUN+c3THavPAVeEXxkC9I21e6uA27MOblLntxvokY6K9IAbSGGiLgMERFy3hCQx2QQyIgbUM8KGe\/Bc8ZTagtS07u1QvD2z8fsIAU\/zO0faRlSMSRMzOrQPGho+d3\/AJ+fW5OZngxWv051SCHx5kU0fEDPatfJyemlkwRMe3T12On4E5eX7BEHKAfkn4Zs4Y9Pvu83P2rZOXDP0zsblvtTlv0qWNCxyvCK8FH4sTHOqZE6GAnbLD4\/EyKc\/JMD55QHyIFr\/ddml+RZAhzF617ap4oS3jMw95UGxe6hz04ZSOfvze0sQVsUV9GBPlNkHTZpyBlb9xbXTShQypi5k2uqOpxUCmGPBNl+cOko7xIZ+0dWrZeUiLrxYe2KgRCy\/MLsZDDvX1xK\/ZL0T7MnZw+M9O23946Iz53AgHTiboMNK\/8tHJJk\/ZRQxCiGdGno9EzOyVWyzPTi8Y49KuGNjw2cC5lUL+2fPz8bMn3zt9ORJVffFvM22JxNZfPnspFkfhiQxjhhy4MODWHaBMG4fH4+Vkivi5FN0OQ5z1RbfX+qJQCxGIdeNgr\/3wS4dsz3hkSHRkHgQJcwLKiSbrivgS+h42iO3Hjpnt32926lRYpbwYiBlYfxXG5vb8gYgBCJn2eKBZxUC+GGADyJfHjfcWYfHE2ctlB0YY0IhTFAQHecCbYBE0x89cNrdz8gA4sWEjZY4lv5cSdeJhWRcx89EtKDb8i9EJRV+04budDR9BMxGdorhQirqu+481ZB4qeJMuvpC36A\/GwKcV3+Yjixn+ksEetmUc7KTA48VWKSaiUxBOovg2E30QXpsHCza+qd+2RQJqcyRgygmTWuZlrjScu7SYZpZNDMQMZErAIFwAIib2Tn+IgS5noNRmQB3oBoqKxckGzi2X33z4bOqzQWzkwDl6400j5qcobiPtj3ZqvnVDnpOHM9HJDOAk5T89cjY+9Xj0uTmjTD3tEDGb+NZPdGdl9vKSnZ5dsAtROtTfYzs29Nm24UL8bM34ppXbQKEf9E8CkfTk2RWREp64zUf3kvCt0NNjkT6yAn\/Yyv8QMeTgB3Dbi2daQLFnSWhHH8dcdNoCKFP3rldvtjt3bbDXXDcUiZa++GvZg4Ueu\/Ga\/ug0qN\/OXmycqGA+5k0DdVuGVm7xpdXLJgbaLmAQLA6EC9CyiAExcJUBnhG4WrqaK\/aA5NUWdeUy1znJg5+k8LCrO8tpCZs4ZVI2cuCb+d4bR6JNeEVQ0GaAjXlLv40gRMwMccKpR5SN\/4sOV+zpc\/PGaQwGTleop92l+aXIbtYbfYry\/Mul6ASGzf3UhYVY6Fy68u2hy9F+H2\/GkaBhjCSocxvjnokEQqRZjP6c+jA+9fjACQn5EHPRPFwLac+1hHyEfZxLBOCxqblIoM3FDyTzMK23Q7AkHwjG161F4vB+1abuS7IfMSVtKouBkIHor15YbF0+KVokXFrHvWbKFwMc2fPDeO41mwgf+tjd1g0p8RI3sbJpPzs9H4uR5KbOpl1sM8dOe9+YXzs+FI3RH58uMC7ihDtFDgREpHGsEJ1+TES3gjh1cRGDyOCUhY2+EH2S0rcvSqMDDYYyyuQHokOEcpsxcSEe6MPczMdYCCiE0XB\/b+wjz8jgRzxB9MfYxj57+80b7faJYfPbUJF5zX\/wscYQFeByIrpd5Cc4nLBEZnvw6Vn7R595NrqVNh8DG8\/EkIJycdCmWuAL8Xu\/br2+PX6llTMQ\/XWrvHGjWiJefCzyafB6pV3KgMJew8CdO4ftZ28v2D984zar9AHJNQNkvMDtFVDOTTY7HhT9+3u3Wfg14bAf4ob3tIQ2z7OZ+2YZbswT0WZ+18s3Gs+s8K0bvmlDnn6crpBuH+kzhM\/elwzbD71so73u+uHYB+z+zEhfdHunL\/pURYTQB+AzIF8MCJDL0SCFqL\/PT9vNgwUbim5J\/cRrNsdCCxu+4gdi5r2v21LRO3aS3FLm9MXHGY\/iZ2yAqGGOlfzKLa1miwr4YV25tgFl5hfEQCkGor9qpaqbU8dpSzk0Z2aNKgbyzQAbSS0RsGGBcn1pA9LaYQdpdfXYHnx2yXi\/TXirp9x4L906ULQJwgSEDRA1ABtiwUUMZTilfM9rrzEEw2Chx+jPN5OoB26L85FCGdvUF39riTE5pfGTmbg+6s+pzC07Buy20Z7odGQI8xrAIwiNA4Ve40SHWzTMX4hOfTiR2RCdvvwvr9sajTMcv6OFPvjMyYtv9JSxp4E6QB1zAvIhnkw8BE1ciBiAoAA+V9iv0Xn3s9HjarzOZKC3M8OqOyoNIAY6hoG0Z0HSgivVrlRd2liV2r79\/IIlX0vPKQnzlRsD0ZHWJmnnpOHY1MrXj489e8m4jcRmHP6LH1HDLZgfuHbAeKaGh0evGS5EIqUQ3wrCFs7FrRTeIcO4PNzLcy\/LUQO+qfOqsaH4ZObGLf22OdJZm4MXvkVNjNgQa8CfzcHuImLjQK9xmwobwP\/fPfZi7DfCBnHB\/MRAvSMZt9tpSz6cl7kZF3sSA4WeWMAl7SqLgawx0Js1h+SPGBADjWOAzRpBEI5Imc0stJVqV6ouHKPaPCcBiIa0fviYZg9tbODhps2\/3imHdn\/Q1\/shRBjb46eP13nKMyd8o4hbKRfmlqw\/2tB53oV62jMHKV+NntjcFz\/4ezlqcHpmwXgu54n469grt16u39gTv0eGvqAol4\/PRLeI+mhilxaWYtEUHcDEZf74vUjAuOBAxIQxUA\/CuCnjI75iT5uXNozJeOQdvFTO84wBvKxUDJRnoHUtJGBax7VmEgMtZaBSgVCqHW+k5XkS\/tWfdJ5NNGlrZBm\/yo3H5hyepFCmDymnKn6qwakCJyaA+uHh7GkAABAASURBVKTvbNKnZxYN0RLdyYm\/\/jxYMCPPiQi3hBiPWymkLrwYN9I3RooQWLYeQ\/TwAjrEwV+dWY5vj3HS8rnvni\/6oC0CY2Jzv+EfD\/PiI+P6baxCb0\/sG3ZHMgbsxJ3kAx7dX9o4mO9qvs8GowknIkE2Efnhdj+98bJSMZAlBiRgsrQa8kUMtJABNrZy0\/Fa\/G89e9G4VZJ8+yt9KxmDdmlANKTZsVEHyFeCtLacPvhDqpwqcGJybGou\/row4iL0nfzlRb4WvWwuIHp6euKpXbwhMmLDlT+wH3\/hsp2\/vGQ07YtERl\/0iboc1TPGsecu26lZSpEh+u9Lx2ciEbJyMhMV1\/2HMEI8xO+QGSnYtpG++Ovd\/hAxHZiT1IHfng\/TND7Ces8zH6LsV945bvyaNWXq6A9\/CCLKeYJ87R4Gor9u3ROsIhUD3cQAm1CxeKkD1HtKPgQnEudmF+OvELudEwo2f8r0A+RrBZtkWt9G\/MvffUNM4Hc4D78rlBQkbN6jG1Zu49A20iPxsyg8oOvCAcHg49ImRKR\/DPRERt7Oi3SZmjF79vxiZLH4uZKkH3FF9Adj\/u1Xb46\/Eh0VV\/\/j5If5MfgpD3lAH0C+FEq1oc6BWEme3pQatyV1u3ebHT1qNjrakuk0Sb4YkIDJ13rJWzFQFQOVCoRkOzZsbr\/wzMhEdFshnNQ34UaIjDe\/ZND2XMeWb6vfsMEXNtNwTs8jIICXi6W0AcXevMtv+nzmsfP23IUFox2bOGO9dNvAylt0oxMQvh6NeODWCreHaANoh4\/YuLVDma9NI1oKvZTMiCi6IxO\/Offk+aunLnAJt5b4n3NJ3D9688bVWrjuQ0lFFk6RomT1P++zaiiRwd+06rQxPMa09rKJgSwxIAGTpdWQL2KgwQywIYabF5sTZezhVJSxu43Nmc12YnO\/reDqyQQbOsKAPt6+npQfBrxz5\/DqEDzb8aXjF1bLnsHGt2cAz5RQ9rowxU4b8KXotk1Yh++Unz43b3\/8\/Qv2zt980v7mJ5+yn\/n9E\/FpC3UTkWArcE+IQgREXJRYuNkTO3zRlm8M0bwv+jTti8QG+UKU9+dX6Oui5ZaxoTWnLMn14FSIW12cvNAPFCI19Modg\/E6UE72wVYO7q+3q2UM76tUDGSFgeivWVZcaYwf\/lK85GjV2pP9VRYDeWAgzUc2r0puDYTtaD8RiRcfj7w\/T3LHrg3RJrzJq+pOedD1y09ejG+x+GBJEcPGjs3rSSl\/KSF0ku0QYrSdiEQJL37jhW18y4fbSvPRnZ3Li8vxb\/t845mL9s0IiJGJKO6JqD1ihxTRgViBH8ZyUP7ET9xgH37rDrt1fCh+8BexwXtc+EFExqJteOsHEUQ\/+OXZE0CZdpwE+cO2E5EPzjcv7OPEKK0P\/UIwBghtnmeeSsbw9krFQNYZ6M26g9X4h0jxF+SR977kq7F7P6VioJMY4F\/dlcTj7di0k+0RBGzCSXut5enLy\/aFp5ZSuyNQqGBD9o2dcghvg61Yu4lIjHArhjbHz8zZ9KUlQ7gsG0+pYDVbiFx44uxl+\/4Lc8Ymz0Otf\/jem4w0FBkrrdf++fabNxlC5qNvG7M7d220vS8ZsVgsbVo5teKbRXAKn4gI743N88VS+PY64ivVBzHHqRModUJVagyfS6kYyAMDHSVg8kB4Z\/uo6DqJATZbNl2PiY2PMna3NTtl006bg1sygLpibagDE9FpxkQkYhAtlAHipZd7PRSuYHl52SZfnF\/zTAwxX6kumyBk3h48v\/KKa\/vs772m1\/7lj45W9PMP1cyVdCZ58kQ94g5RQz63OHbMbP9+s1OnchuCHG8eAx0lYDhlaR5VGlkMdAcDCAJAtIgVTiQ4hQCUsTcK4VtqESTAx2ZDd7iNlG9BHUu8WRc7bUnTwG2gj\/2NcbttfNh4piUpXnrMrNDbYyN99X0kwo\/zxe9W8XxPKb+iadf8h0BcY4gKxAuKnaywVpWcUEVD6T8x0FEM1Pe3NWNUyB0xIAbqY4B\/sbNRgvA2RDWbcLUe8C0kbvG4KPH3zYS3qnxj56vdtPU5ECPhSYO383pPfSxOSHhANqlTCtEn4VBkfNm1A9aIWGsdAwEUxsCzOsQwEZ0ikYIwXsrlgMAp10b1YiCPDER\/bfPodmmf\/ZmX0q2qqz1x4oQ5FhYWTBAHnXYNfPPErH3x++dtaWlpFZS\/8Ni5hlzvZ2bnDSR529gf3dBZXjJu4YD+3uVo\/uU1c95x05Ddet2gPXFmLm5Hm+s2FgzgL34yLu3ueMlg1H8pxsa+ZaOMnfpbxwftHdFtnpdvH7BIr0QfAss2EH0Kbh\/utZdt67Mffdnwmnnp02rg6z9763Y7+LottqHfVmMkTofHi2\/w5\/ZkSvzU0y6P4HoAC\/PzbV+XPPLnPkcXern\/clkf\/dXNpd9FnW6GeGGyAwcO2L59+2IcOnTIJicncw3E2NTUVK5jSFuDZsT16PFJA2nztcrWjLhC34nvtx86aTMzM+vwmUdP132d\/N5DT9lHP7eCD336SaPM\/N958qR9+jszNmxztmvT4iquKcxZct6XD5y1V25Z2yb0lxgYk3Z\/7+ZL9pM7wUWjjJ058eEvvnfabhietzeO99i+63ttb5S+aXzZ3nb9\/Gpb2teLetfs\/On09fCYPV78fM2m2XXrRruXDM7UvXaMH6LeuMKxyuVPnjxpFy9eNNJybeutb2Vc9fpaTX\/imp6eZhvrOHSUgGmWeGHVDx8+bEeOHIlx8OBBGx8fzzXGxsZsx44duY4hbQ0aHdd3ZjfZfU8MxvjEY4NGOW3eZtsaHVfS39HRURsZGbHh4eE1wAaGtozWfK1MLW+xY9PDa8an\/N25LTYaXYPTS0P2+Pk+O36+N0oLdm6hP26bnPcVN43H9i2brvpJGzCxbZNRH8YVlt0Hj48+jPM3d2+3\/+NHr7cP33WD\/fjrrjfiBOE4teZZs8FrdsRj1jIG\/uMnCP2mnIwX33\/sNTtifryeMvZK5yZuUK49cTX8s6PI5+n27dttcHDQuD7L+VVvfSvjqtfXavoTF9eEdeD\/OkrAsD6IGAdlwMO9biOPDZBPs1OXxJ49e2zv3r0xdu7caUNDQ7kGH4h8MOQ9jqT\/jYyL95N89eSiFQqFVVD+6jMLLV\/7RsaV5Izy+NYNcYx9fX0Wgti3bxww6mlXLS4t99tnj1+Ox2YsH5v8VyYv26nL\/fbCXK\/19PZYb0+U9vTYczPLEZYsbd67fmBzPFY4DmO9\/sYNRdck9CHZDx9GNw\/HfVnXjz98wcAv\/fmLRrnaeMP233i+1\/7L9\/vs331z1modr5p477r5GvvFt0\/Yh+4csw+9Zcwoh\/6UyhMrcYNyvjb7Wkz6yfoORcI6aW90udVxNdr\/YuMRF9e9deD\/ejspJgRJiDA2t4c28sXs1AndywAPPnbbNzvCh0fDlfcHYENbvXm+bXRxfsn4pevRkfWj8aBu2rzJh1x5WBa\/sa8fpTLLuYuL1uivITdqPOIiPo+kknhp4+0rSRvlayVzqY0YaCQDHSVgGkmMxhIDpRhA4JSqz2NdLZtluTjTNlO+Esw3jh59bs4ePXU5HmJ8YyFO+cPfgHv7xNWfF8DuwE\/\/qnIlX+1O88HH8rpGilWujWrHow9wv8K02njDvuXyzFmtr+XGVL0YaBUDEjCtYlrz5IoB39jSnKYOpNXVZCvTiU2GN9aWadaQ6mZsluEJQvg16InNfbHPp2bNenp6LHx1Pu9tKcdxuXoL\/hf6EJjX\/L5RaA\/z8B+W680nxyv21fXkPNXEm+xbaznpa63jqJ8YaAYDEjDNYFVjdgQD9Wx6jSLAN7dfe+Cs\/foji8ZvBjVq7FLjNHKzRBTBJbeNnjx72fyEZWJzv01sXhEx3DLCH391ftrtI+prAZswpzn44P2JjzK+kXd7MqUOJO1pZeYBpdpTB7x\/u2\/fhL64T55SB7ysVAxkjQEJmKytSOv90YxFGGBzY5Pzaj7MKWN3WzPT1M3t+AVD1DRz3maMDWcffsuO+DeC+HHCiUi8MA\/vcfFnYOYWlqzRHMMVL+UDvACO9eO2E8AnfADYSZOoVEiF8\/ACwJH+9I\/WcDzEThZu39Qbe5KzhpZ37zY7etRsdLShw2qwzmAg\/W9ZZ8SmKMRA3QywyVXzvEXdE14ZILm58TKvK1XGRuz5PKWIEz9hCf0eHemxu16+wT78lsp+MyjsSx6uAPkQqQLw8Zn4gd2wHXnWObmRx6c2L9tIdUmkzTM7v2SDvcur\/Yid8Zln1VgmkxZTmS41VeMTvnnnWnz1vkrFQCsZaL+AaWW0mksM1MgAH+o1dm1Kt1Ztbo12Ptwow7FvmxiOT19CWyX55MkHZfrBT7WnG2zkiNVbRgdtbmE5FjqcpviYjJtEqXnmlnrsZ28vGL+JlDzxYZxS1xR1gHatgMeOn4ByK+bVHGKgHgYkYOphT33FQJMYKLV5UQeaNHVTh2VjDEXMpgEzfgvpzp3p3zgq5UzayQenU6UEh4+H8PB8mP7usRftk988Z3xLyn+TqdIxw3E8P33ZSgqzkAvvQxreaqLcKuT1umoVP1mbp9v9kYDp9itA8WeWgaxtbo0iChHDSQf\/0ud0Ys949R9DCJBSJyylNmLqQDKeBydn7TcfPrvGzMPFfO0bEbOm4kohbZwrVYY42xwJNC8nU2KIb1Pt2rBaxXisOxytGpURA2IglYHqPzlSh5FRDIiBRjPAJsZmxrg9PT3GZhjbKngugz5ZB5t1s3xEHDh3yTnSTjdo\/wffTv+9GEQMY9CGNIli89w6NpBsulrmlIgHiwHiiDEQdIA1Xm2Y6UwLnDt2zGz\/frNTp1owmabIGwMSMHlbMfnbVQywmXFa8b\/vucYOvrpgtdxqaSdhbPqg0T6UEj\/UAbhDGPjcsS067cDutjBNe8DY6\/1bRWmxMF418xS79YXd51MqBsRAeQYkYMpzpBZioO0MbB0utN2Hah0ITxnKPQxb7di0D0UDZUd4woK4QABysgEoe7swRdxQnrjyXhryDt5bw7eKOC0BabEwbiXzIIBK3fryOZWKATFQngEJmPIcqYUYEANVMsBpArdGwm6UETWhrZ48oiEUMYgQytiT41KXtCXL9J3Y3L\/6cj3qES8vu3b9raBisVQyD+MWAwKnWJ3sYkAMrGVAAmYtHyqJgQoZULNiDLAJt+qUAbFSyclHMV9DO2O5iNl93VD80r33\/uBW89tHYVvyiBjSalBK4FAHqhlPbcVANzMgAdPNq6\/YxUAbGEDgNHra5MbPHKDaeVzE0I9nYr729KzxLSTKaahpjl1Xv3UUjhne+grtyosBMZDOgARMOi+Zt8pBMZBVBpJiIvSTOhDaGp3nNhXPqoC051VKzee3vhAvtCPlW0hpIoY4AO2qQSiS6McYnPxgpyyIATFQGQMSMJXxpFZiQAxUwQAbclrzZp8yuAAJ5+ZWD6ImtKXlOU1Ju\/VVksBDAAANBElEQVQ1sbkvOoVZWNelnlgQK4269bXOMRnEQJcwUKOA6RJ2FKYYEAM1McAGHYqY5CkDYgHUNHiRToyXJkBojoghddAWeLlUOnHlwV5+XoB2yViw1QrGqrWv+omBbmegIwXMrl271q0rNpCswAaSdpXFgBiojwFETNopA6ch3N4BH\/3TM\/bgs0v1TVRhbxcs4fzhLaZSYuKWsSH7v95xnfFVbEBsFU6rZmJgLQMqNYyBjhMwaWIE2+OPP26AvLNHHhsg73alYkAMNI6BUBik3eJ5cGrZvvzkxbonDOdJDkYdSJuf0xlEDX3CUyPKDr9dxBhuUyoGxEB7Geg4AYMYaS+lml0MiIE0BjgBKXqL5\/iFtC5V20oJkJLzPz4Tz8XJSjgGgoUy9rhB\/v\/IVwS7d5sdPWo2Opovv+VtSxjoOAHTEtY0iRgQAw1nAIFR76AIDQSHj1ONAPH5GSPt1pePqVQMiIFsMCABk411kBdioOMZQExYkSj5qYRS9UW6pZqLCZBS41MHwgGT5bBOeTEgBtrPgARMhWtw4sQJcywsLJggDnQNVH8N3PnSEVtaWlqD5eVle81of8P\/Tm3sX143Ztr8+LN7R9+6tlrf6tdXnGWTswq3udw1k4CpcMkOHDhg+\/bti3Ho0CGbnJzMNRBjU1NTuY4hbQ3KxJXbeDslrl2F0\/aaTbM2MzMTo2fuvL184KxhT1vPRtuYJ5y\/MD8T+4MPjZ6rU9YsyYviytdnP+s1PT1d4U6Xr2YSMBWu1+HDh+3IkSMxDh48aOPj47nG2NiY7dixI9cxpK2B4sr+dfnjr7vefvmdN9iH77rePvSW6+yuH9jc0uswnP\/Dd91glNOupXptuhYbcC2ePm0v+Qf\/wMZ7e5t+jXTyeo2MjFS40+WrWW++3K3NW76ZxNekAXkfhTw2QN7taemePXts7969MXbu3GlDQ0PVI0N9hoeHbXBwMNcxpK2B4srPdTm6edjmC0M219Oe65D5066hRtl0LTbmWiwUCjYUfV41al2KjdPJ69XX15e2reXe1pECJk2MYAPJFcMGknaVxUC3M8C3ckCzeODdK7\/2wFn7j48u2j\/\/4vNGuVlzaVwxIAbyzUCa9x0pYNIClU0MiIHKGUBM8KZcEL6ttvIRSrcs90K50r1VKwbEgBgwk4DRVSAGxMAaBpotLjjV8Rfa8Q2kcHLeihuWlRcD2WBAXmSRAQmYLK6KfBIDbWIgFBdJF1olLvAhObfKYkAMiIEkAxIwSUZUFgNioCgDjRAXxV4QF\/7ac1EHurRCYYsBMbCeAQmY9ZzIIga6loFi4gJCqAPk60X4un\/GOnl+wY5NXbKT0\/PWjGdumEMQA2KgsxiQgOms9VQ0YqBuBpLiwmxlyNvHh1YyDfiT1\/0zT09Pj527ZHZmdtEmNvdF6I9H53YVDxLHBf0hBsSAGEhhQAImhRSZxEA3M+Diwjng1AWxgd1tjUgZ731v3GojkWZ5zdjgqnjxsRExnlcqBsSAGEgyIAGTZETlzDEgh1rPAOLiF35kzD7w5mtjUG6GF5cXS4\/aiGduSs+gWjEgBvLKgARMXldOfouBFjDA6UuzpuEW0ccfPGvfPbts33hm5fmXcC7mBqFN+S5jYPdus6NHzUZHuyxwhVsJAxIwZVlSAzEgBhrNQPiumdGRldFPTi\/ED\/GulMwa+cyNj6lUDIiBzmFAAqZz1lKRiIFcMMBtIX+RHQ6PjvTY+KaV32pBxHDq0oxnbphLEANioIUMNHkqCZgmE6zhxYAYKM8A30B6\/Q3Dtvu6IfvpH9xqzXrmprwnaiEGxEBeGJCAyctKyU8x0CEMcMJSLJSx6CSmVH2xfrKLgRQGZOpwBiRgOnyBFZ4YyCID3CJK80vPvaSx0sW2Y8fM9u83O3Wqi0lQ6MUYkIApxozsYkAMNI0BbhGFImbrcMEoY2\/apK0eWPOJATHQVAYkYJpKrwYXA2KgGAOIlZ9\/yzY7+OqCve+N24xysbayiwExIAaSDEjAJBlRWQx0BgO5iWLzQG5claNiQAxkiAEJmAwthlwRA2JADIgBMSAGKmOg6wXMrl27DFRGl1pVzIAaigExIAbEgBhoIgNdLWAQLo8\/\/rgB8k3kOXNDT01N2W\/91m8Zaeacq8Mh4lFcdRDY4q6dul7Q2KmxKS5WNz\/o1PViBTpVwBCbUIIBLupPfvKTJVrks0px5WvdOnW9WIVOjU1xsbr5QaeuFysgAQMLghgQA2JADIgBMWBm+SFBAqbCtTpx4oR1EjzsToqJWBRXvq7TTl0vXYuNuQ4vXbpkAD6bjU69Fj2uTkwlYMqs6g033GB79uyxAwcO2L59+zoGxEPopIor++vKOmm9sr9O4d8lrVlt6xVyeMfdd9s\/+cu\/tH1RGtqbke\/k9WIPYy\/jM6STIAFTZjVZ9MOHD9uRI0cEcaBrQNeAroEWXgP\/6nd+x9796U+L8zo5Zw8rs9XlsloCpoJlQ8Ts3bvXBHGga6DTrwHFp2u8864B9rAKtrrcNelqAeNfn+Yr1ORzt3pyWAyIATEgBsRAlzLQ1QKGNUe4APKCGGg3A5pfDIgBMSAGKmOg6wVMZTSplRgQA2JADIgBMZAlBiRgqlgNbjWBKrrkoikxAbNcuFu1k50YGzGBqsnIYAfiABl0rS6XiAnUNUiGO3dibMQEMkx7Ta4RE6ipc4Y7ScBUuDgsPreaAPkKu2W+GbEQEyCfeYerdLBTY2K9QN7jw3\/iAOSrXN7MNicWYgLkM+tojY51akysF+ik+IiFmAD5Gpc8k90yJWAyyVAXOcUF3kXhKlQxIAbEQCoD+ixMpSVzRgmYzC1J6x1ClYPWz6wZa2FAH661sNbaPlqj1vLdqNn4HASNGq+F43TlVBIwwbJz4Sbh1XwgeR15t+chdb\/DNPSbeAD1oT0PeXxOwv3GTlxezlOK70nkyX\/52rkMcF3m9e9VuVUhLkCM5drmpd7jISbyefG7Ej8lYAKWWNwkvNoXn3rybs9Dis9J5MHvSnxMxkW5kn5Zb0McSSR95jqkTdKucnYY6Jo1yg7l8iTBgF+DfFaQT1TnuigBk+vlk\/PlGPC\/sJ6Wa5+XeuLhAykv\/najn528RsTGmnpKXhADrWZAAqbVjGu+ljHABg+Y0FPyeQebRifF04D1yNwQnbxGXHsA0j0lL4iBVjMgAVMh4\/xF5UMJkK+wW+abEQsxAfKZd1gOxgywXo7YkNM\/uOY8DvI5DSPVbY+LNLWBjJligOuPtQLkM+VcHc4QCzEB8nUMlbmuEjBVLAmLD6rokoumxARy4WwNTjY9thp8qqcL8YSoZ6ws9PVYsuBLo3zwmDxt1LhZGofYsuRPI3whJtCIsbI0BjGBLPnUCF8kYBrBosYQA2JADIgBMSAGWsqABExL6W7KZBpUDIgBMSAGxEDXMSAB03VLroDFgBgQA2JADOSfgfoFTP45UARiQAzUyAAPBtbYtaO6iYeOWk4FkxMGJGByslByUwwkGWj0psl4aUjOW6pMf68P826rNy03ZlhfLF\/Kh7BPqXaqEwONYEBj1MeABEx9\/Km3GOgoBvimQhLFNnXstO0oAoJgiC8olszCQzXtSw6mSjEgBipiQAKmIprUSAyIgWoZYFOvtk+97YvNWcyenK\/Sdsl++SzLazGQbwYkYPK9fvJeDBRlgBOBEGFDt2MjT9po+LikIcJ5Qjt5ryMfwu2eFqvD7m3CNLSTD5HWjnrspMDzpA63e1mpGBADrWVAAqa1fGs2MdASBthcOU0IgY3JSd3ueeyAchK0pa4eMIaD8RmL1G2eYqMOuI00tJPH5qBM+0pAW+\/nKbZkX+qwkQLyghgQA9liQAImW+shb8RA0xlgQ2bTBuTDCSknEdZnIY9\/jfSj0vFoB2fMTUqZvCAGxEB7GJCAaQ\/vmrXtDHSvA775agPu3mtAkYuBTmBAAqYTVlExiIEqGUDEOKrsutocAcQYq4acZqqJwWMmDcNljKQtrFdeDIiBxjMgAdN4TisaUY3EQCMYYONMgnHZTJN2bNQB8g7aYWsmmMPBvMxF6jZPsVEH3EYa2qmrFYzDeCGwpY2H3dul1csmBsRAexmQgGkv\/5pdDNTMABtsGnzAZF1o942ZlHbUeUq+UtCHMbw95WJ56oDXk1IOgc2RZsfm9Z6GtkrztHP4OKTYSB2UgZeJNSxjT7NhF8SAGGgKA6uDSsCsUqGMGOgeBtiEHfVGzTj1jpGH\/sWESrfEn4c1ko\/dxYAETHett6IVAy1noJYNvpY+zQ4siz41O2aNn8KATJlhQAImM0shR8SAGBADYkAMiIFKGZCAqZQptRMDYkAMtJ8BeSAGxMAVBiRgrhChRAyIATEgBsSAGMgPAxIw+VkreSoG2s+APBADYkAMZIQBCZiMLITcEANiQAyIATEgBipnQAKmcq7Usv0MyAMxIAbEgBgQAzED\/z8AAAD\/\/6GzH30AAAAGSURBVAMA0jUgUgh+KX0AAAAASUVORK5CYII=","height":337,"width":560}}
%---
%[output:0443f1e2]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]  The 5 approved drugs breaking the Ro5 with the most violations:\n","truncated":false}}
%---
%[output:2eef019b]
%   data: {"dataType":"text","outputData":{"text":"[08:55:02][INFO]    AMPHOTERICIN B          MW  924.1  LogP  0.71  HBD 12  HBA 17  violations 3\n[08:55:02][INFO]    SIROLIMUS               MW  914.2  LogP  6.18  HBD 3  HBA 13  violations 3\n[08:55:02][INFO]    EPIRUBICIN              MW  543.5  LogP  0.00  HBD 6  HBA 12  violations 3\n[08:55:02][INFO]    PACLITAXEL              MW  853.9  LogP  3.74  HBD 4  HBA 14  violations 2\n[08:55:02][INFO]    DOCETAXEL ANHYDROUS     MW  807.9  LogP  3.26  HBD 5  HBA 14  violations 2\n","truncated":false}}
%---
%[output:7d3137b6]
%   data: {"dataType":"text","outputData":{"text":"[08:55:03][INFO]  --- F02 | Section 6: Summary  [Foundation L1] ---\n","truncated":false}}
%---
%[output:0ac3f91a]
%   data: {"dataType":"text","outputData":{"text":"[08:55:03][INFO]  1. Descriptors are numbers fixed by the structure. Check them by hand from the formula and by counting -OH and -NH.\n","truncated":false}}
%---
%[output:607fe1fd]
%   data: {"dataType":"text","outputData":{"text":"[08:55:03][INFO]  2. Descriptors with the same name differ if their source (formula) differs. We saw this with LogP and HBA.\n","truncated":false}}
%---
%[output:21a60380]
%   data: {"dataType":"text","outputData":{"text":"[08:55:03][INFO]  3. The Ro5 just adds up four comparisons. A hand-written expression reproduces it, and passing is a guide, not a guarantee.\n","truncated":false}}
%---
%[output:32cc463d]
%   data: {"dataType":"text","outputData":{"text":"[08:55:03][INFO]  4. A salt has a counterion in its SMILES. LogP then differs from the value calculated on the parent molecule.\n","truncated":false}}
%---
