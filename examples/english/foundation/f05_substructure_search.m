%[text] # F05: Find substructures -- SMARTS and PAINS
%[text] **The question in chemistry:** "Pull out every drug that has a carboxylic acid." "Remove compounds containing structures that disturb assays." A chemist decides by looking at the structure whether a functional group is present. How can this be done automatically for thousands of compounds?
%[text] **Computer representation:** SMARTS: a pattern language that writes a "class" of molecules. Where SMILES writes one molecule, SMARTS writes a condition such as "an oxygen carrying one hydrogen". The pattern is matched against parts of the molecular graph.
%[text] **The idea of the check:** A pattern only tells whether it "matched"; it does not guarantee the functional group you meant. A short SMARTS also matches other, similar groups. So we (1) compare every entry with a table of answers written by a chemist, (2) cross-check with another definition (the RDKit Fragments), and (3) confirm that known PAINS structures are detected.
%[text] **Prerequisite:** F01 completed; no extra toolbox (MATLAB only)
%[text] **Raw RDKit calls used:** `py.rdkit.Chem.Fragments.fr_`\* (counts of functional groups as defined by RDKit; used as a check)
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
logSection("F05", "Section 0: Setup", "Foundation L1"); %[output:3f9c9549]
emk.setup.initPython(); %[output:21b2db7b]
logInfo("F05: setup complete"); %[output:45fea2a4]
%%
%[text] ## Section 1: Find functional groups with SMARTS and compare with answers written by hand
logSection("F05", "Section 1: SMARTS and hand-written answers", "Foundation L1"); %[output:47e4a4f2]
%[text] **Meaning in chemistry:** alcohol, phenol, carboxylic acid, amide, amine. A person can tell them apart from the structure.
%[text] **Computer representation:** SMARTS. \[CX4\] means "a carbon with 4 connections", \[OX2H\] "an oxygen with 2 connections, one of them a hydrogen", and \[NX3;H2,H1;!\\$(NC=O)\] "a nitrogen with 3 connections and one or two hydrogens that is not attached to a carbonyl". `emk.mol.hasSubstruct`(molecule, pattern) returns true if the molecule contains it. Pass a cell array of molecules to test them all at once.
%[text] **Check:** compare every entry of the 5 molecules x 6 patterns table with answers written by hand from the structures.
names = ["ethanol", "benzene", "aspirin", "caffeine", "acetaminophen"];
smiles = ["CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "CC(=O)Nc1ccc(O)cc1"];
nMol = numel(names);
mols = cell(1, nMol);
for i = 1:nMol
    mols{i} = emk.mol.fromSmiles(smiles(i));
end
patNames = ["ring", "alcohol", "phenol", "acid", "amide", "amine"];
patSmarts = ["c1ccccc1", "[CX4][OX2H]", "c[OX2H]", "[CX3](=O)[OX2H]", "[CX3](=O)[NX3]", "[NX3;H2,H1;!$(NC=O)]"];
%[text] Hand-written answers (rows: patterns; columns: ethanol, benzene, aspirin, caffeine, acetaminophen)
expected = logical([ ...
    0 1 1 0 1; ...   % benzene ring
    1 0 0 0 0; ...   % alcoholic OH (ethanol)
    0 0 0 0 1; ...   % phenolic OH (acetaminophen)
    0 0 1 0 0; ...   % carboxylic acid (aspirin)
    0 0 0 0 1; ...   % amide (acetaminophen; the ring carbonyls of caffeine are aromatic, so uppercase C does not match)
    0 0 0 0 0]);     % primary or secondary amine (none)
hit = false(numel(patSmarts), nMol);
for p = 1:numel(patSmarts)
    hit(p, :) = emk.mol.hasSubstruct(mols, patSmarts(p));
end
disp(array2table(hit, VariableNames=names, RowNames=patNames)); %[output:59e3f6d3]
if ~isequal(hit, expected)
    error("f05:handTable", "The SMARTS results differ from the hand-written answers");
end
logInfo("Check 1: the results for 6 patterns x %d molecules all match the hand-written answers", nMol); %[output:07dae690]
%%
%[text] ## Section 2: The pitfall of short SMARTS
logSection("F05", "Section 2: The pitfall of short SMARTS", "Foundation L1"); %[output:5c88d013]
%[text] The short patterns often printed in textbooks also match groups you did not intend. "\[OH\]": meant to find hydroxyl groups, it also matches the OH of a carboxylic acid. "\[NH,NH2\]": meant to find amines, it also matches the N-H of an amide.
%[text] The precise patterns above avoid this by adding conditions such as "the type of carbon" and "not attached to a carbonyl".
naiveSmarts = ["[OH]", "[NH,NH2]"];
naiveHit = false(numel(naiveSmarts), nMol);
for p = 1:numel(naiveSmarts)
    naiveHit(p, :) = emk.mol.hasSubstruct(mols, naiveSmarts(p));
end
disp(array2table(naiveHit, VariableNames=names, RowNames=naiveSmarts)); %[output:44cdab99]
aspirinIdx = find(names == "aspirin");
acetIdx = find(names == "acetaminophen");
if ~(naiveHit(1, aspirinIdx) && naiveHit(2, acetIdx))
    error("f05:pitfall", "The expected pitfall was not reproduced");
end
logInfo("Check 2: [OH] matches aspirin (an acid) and [NH,NH2] matches acetaminophen (an amide). The precise patterns do not"); %[output:6b10808f]
%%
%[text] ## Section 3: Cross-check with another definition
logSection("F05", "Section 3: Cross-check with the RDKit Fragments", "Foundation L1"); %[output:704b74b4]
%[text] The hand-written answers cover only 5 molecules. To check on more molecules, compare with another definition.
%[text] Fragments.fr\_\* of RDKit returns the number of functional groups as RDKit itself defines them (cookbook section 9).
%[text] For the 30 everyday chemicals and the 200 FDA-approved drugs, count how often a pattern match agrees with "fr\_\* is 1 or more".
%[text] Rows that disagree reflect a difference in definition. Look at the names and judge for yourself which is closer to what you meant.
ev = readtable("data/list/everyday_chemicals.csv", TextType="string");
fda = readtable("data/list/fda_drugs.csv", TextType="string");
allNames = [ev.CommonName; fda.Name]';
allSmiles = [ev.SMILES; fda.SMILES]';
nAll = numel(allSmiles);
allMols = cell(1, nAll);
for i = 1:nAll
    allMols{i} = emk.mol.fromSmiles(allSmiles(i));
end
logInfo("Read %d everyday chemicals and %d FDA-approved drugs, %d molecules in total", height(ev), height(fda), nAll); %[output:8b3e3cd0]
frCount = { ...
    @(m) double(py.rdkit.Chem.Fragments.fr_Al_OH(m)), ...
    @(m) double(py.rdkit.Chem.Fragments.fr_Ar_OH(m)), ...
    @(m) double(py.rdkit.Chem.Fragments.fr_COO(m)), ...
    @(m) double(py.rdkit.Chem.Fragments.fr_amide(m))};
cmpIdx = [2 3 4 5];   % alcohol, phenol, carboxylic acid, amide
cmpNames = ["alcohol", "phenol", "acid", "amide"];
nDisagree = zeros(1, numel(cmpIdx));
for k = 1:numel(cmpIdx) %[output:group:3f683c1f]
    mine = emk.mol.hasSubstruct(allMols, patSmarts(cmpIdx(k)));
    ref = cellfun(frCount{k}, allMols) > 0;
    nDisagree(k) = sum(mine ~= ref);
    logInfo("  %-8s  agree %d / %d, disagree %d: %s", cmpNames(k), sum(mine == ref), nAll, nDisagree(k), ... %[output:1888f416]
        strjoin(allNames(mine ~= ref), ", ")); %[output:1888f416]
end %[output:group:3f683c1f]
if any(nDisagree > 0.02 * nAll)
    error("f05:fragmentsMatch", "Too many disagreements with the RDKit definitions");
end
logInfo("Check 3: for 4 functional groups the results agree with the RDKit Fragments at 98%% or more"); %[output:785a2269]
naiveOh = emk.mol.hasSubstruct(allMols, "[OH]");
refinedOh = emk.mol.hasSubstruct(allMols, patSmarts(2)) | emk.mol.hasSubstruct(allMols, patSmarts(3));
logInfo("Molecules containing a hydroxyl group: %d with [OH], %d limited to alcohols and phenols (the difference is OH of carboxylic acids and others)", ... %[output:group:5766e1fc] %[output:814da6c5]
    sum(naiveOh), sum(refinedOh)); %[output:group:5766e1fc] %[output:814da6c5]
if sum(refinedOh) > sum(naiveOh)
    error("f05:refinedBound", "The precise patterns matched more molecules");
end
%[text] **An example of disagreement:** the carboxylic acid pattern does not match a salt (carboxylate). fr\_COO also matches salts.
%%
%[text] ## Section 4: Apply a pattern to many molecules
logSection("F05", "Section 4: Many molecules", "Foundation L1"); %[output:92cd217d]
%[text] When you pass a cell array of molecules, the SMARTS is parsed (MolFromSmarts) only once.
%[text] The match itself calls Python once per molecule, so the number of round trips equals the number of molecules (see S03 Section 5). This is still less wasteful than passing the SMARTS each time inside a loop.
%[text] **Example:** the proportion of drugs with a carboxylic acid among the 200 FDA-approved drugs.
fdaMols = allMols(height(ev) + 1:end);
isAcid = emk.mol.hasSubstruct(fdaMols, patSmarts(4));
nAcid = sum(isAcid);
if numel(isAcid) ~= height(fda)
    error("f05:batchShape", "The length of the batch search result differs from the number of molecules");
end
logInfo("FDA-approved drugs with a carboxylic acid: %d / %d (%.0f%%)", nAcid, height(fda), 100 * nAcid / height(fda)); %[output:1e043ae1]
logInfo("  examples: %s", strjoin(fda.Name(find(isAcid, 5)), ", ")); %[output:4d631472]
%%
%[text] ## Section 5: PAINS -- structures that disturb assays
logSection("F05", "Section 5: PAINS", "Foundation L1"); %[output:7a107f96]
%[text] **Meaning in chemistry:** PAINS (Pan-Assay Interference Compounds) are a family of structures that give false positives in biochemical assays through redox activity, aggregation and so on (Baell & Holloway 2010). Remove them from hit candidates or handle them with care.
%[text] **Computer representation:** a collection of several hundred SMARTS (the RDKit FilterCatalog). `emk.filter.pains` adds the columns HasPains, NumPainsAlerts and PainsAlerts to a table of molecules. You do not have to run the patterns one by one.
%[text] **Check:** known PAINS structures (a quinone, an azo compound) are detected, and ethanol and aspirin are not.
testSmiles = ["CCO", "O=C1C=C(O)C(=CC1=O)c1ccccc1", "c1ccc(cc1)N=Nc2ccccc2", "CC(=O)Oc1ccccc1C(=O)O"];
testNames = ["ethanol", "quinone", "azo", "aspirin"];
painsExpected = [false true true false];
testMols = cell(1, numel(testSmiles));
for i = 1:numel(testSmiles)
    testMols{i} = emk.mol.fromSmiles(testSmiles(i));
end
painsTbl = emk.filter.pains(emk.mol.toTable(testMols)); %[output:0b491baf]
disp(table(testNames', painsTbl.HasPains, painsTbl.PainsAlerts, VariableNames=["Name", "HasPains", "Alerts"])); %[output:93df777a]
if ~isequal(painsTbl.HasPains', painsExpected)
    error("f05:painsKnown", "The detection of known PAINS structures is not as expected");
end
logInfo("Check 4: the quinone and the azo compound are detected; ethanol and aspirin are not"); %[output:625456ee]
fdaPains = emk.filter.pains(emk.mol.toTable(fdaMols)); %[output:0b338e0a]
if ~isequal(fdaPains.HasPains, fdaPains.NumPainsAlerts > 0)
    error("f05:painsConsistent", "HasPains and NumPainsAlerts contradict each other");
end
nPains = sum(fdaPains.HasPains);
logInfo("Of %d FDA-approved drugs, %d raise a PAINS alert (%.0f%%)", height(fda), nPains, 100 * nPains / height(fda)); %[output:5b38f46f]
%[text] **How to read:** some compounds with alerts have become approved drugs. PAINS is a mark saying "handle with care", not an order to reject.
%%
%[text] ## Section 6: Summary
logSection("F05", "Section 6: Summary", "Foundation L1"); %[output:64c30e28]
logInfo("1. SMARTS is a pattern that writes a class of molecules. Short patterns also match other groups, so add conditions to make them precise."); %[output:906f4689]
logInfo("2. Check results twice: against answers written by hand and against another definition (Fragments). Read disagreements as differences in definition."); %[output:420c4c54]
logInfo("3. Pass a cell array of molecules to test them all at once. For many molecules this is faster than a loop."); %[output:83b8a069]
logInfo("4. emk.filter.pains adds PAINS to a table. An alert is a mark saying 'handle with care'."); %[output:367cbdb7]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:3f9c9549]
%   data: {"dataType":"text","outputData":{"text":"[08:55:26][INFO]  --- F05 | Section 0: Setup  [Foundation L1] ---\n","truncated":false}}
%---
%[output:21b2db7b]
%   data: {"dataType":"text","outputData":{"text":"[08:55:26][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:45fea2a4]
%   data: {"dataType":"text","outputData":{"text":"[08:55:26][INFO]  F05: setup complete\n","truncated":false}}
%---
%[output:47e4a4f2]
%   data: {"dataType":"text","outputData":{"text":"[08:55:26][INFO]  --- F05 | Section 1: SMARTS and hand-written answers  [Foundation L1] ---\n","truncated":false}}
%---
%[output:59e3f6d3]
%   data: {"dataType":"text","outputData":{"text":"               ethanol    benzene    aspirin    caffeine    acetaminophen\n               _______    _______    _______    ________    _____________\n\n    ring        false      true       true       false          true     \n    alcohol     true       false      false      false          false    \n    phenol      false      false      false      false          true     \n    acid        false      false      true       false          false    \n    amide       false      false      false      false          true     \n    amine       false      false      false      false          false    \n\n","truncated":false}}
%---
%[output:07dae690]
%   data: {"dataType":"text","outputData":{"text":"[08:55:26][INFO]  Check 1: the results for 6 patterns x 5 molecules all match the hand-written answers\n","truncated":false}}
%---
%[output:5c88d013]
%   data: {"dataType":"text","outputData":{"text":"[08:55:26][INFO]  --- F05 | Section 2: The pitfall of short SMARTS  [Foundation L1] ---\n","truncated":false}}
%---
%[output:44cdab99]
%   data: {"dataType":"text","outputData":{"text":"                ethanol    benzene    aspirin    caffeine    acetaminophen\n                _______    _______    _______    ________    _____________\n\n    [OH]         true       false      true       false          true     \n    [NH,NH2]     false      false      false      false          true     \n\n","truncated":false}}
%---
%[output:6b10808f]
%   data: {"dataType":"text","outputData":{"text":"[08:55:26][INFO]  Check 2: [OH] matches aspirin (an acid) and [NH,NH2] matches acetaminophen (an amide). The precise patterns do not\n","truncated":false}}
%---
%[output:704b74b4]
%   data: {"dataType":"text","outputData":{"text":"[08:55:26][INFO]  --- F05 | Section 3: Cross-check with the RDKit Fragments  [Foundation L1] ---\n","truncated":false}}
%---
%[output:8b3e3cd0]
%   data: {"dataType":"text","outputData":{"text":"[08:55:35][INFO]  Read 30 everyday chemicals and 200 FDA-approved drugs, 230 molecules in total\n","truncated":false}}
%---
%[output:1888f416]
%   data: {"dataType":"text","outputData":{"text":"[08:55:42][INFO]    alcohol   agree 229 \/ 230, disagree 1: PIROXICAM\n[08:55:50][INFO]    phenol    agree 230 \/ 230, disagree 0: \n[08:55:57][INFO]    acid      agree 227 \/ 230, disagree 3: formic acid, VALPROATE SODIUM, CROMOLYN SODIUM\n[08:56:04][INFO]    amide     agree 229 \/ 230, disagree 1: METHAZOLAMIDE\n","truncated":false}}
%---
%[output:785a2269]
%   data: {"dataType":"text","outputData":{"text":"[08:56:04][INFO]  Check 3: for 4 functional groups the results agree with the RDKit Fragments at 98% or more\n","truncated":false}}
%---
%[output:814da6c5]
%   data: {"dataType":"text","outputData":{"text":"[08:56:09][INFO]  Molecules containing a hydroxyl group: 116 with [OH], 70 limited to alcohols and phenols (the difference is OH of carboxylic acids and others)\n","truncated":false}}
%---
%[output:92cd217d]
%   data: {"dataType":"text","outputData":{"text":"[08:56:09][INFO]  --- F05 | Section 4: Many molecules  [Foundation L1] ---\n","truncated":false}}
%---
%[output:1e043ae1]
%   data: {"dataType":"text","outputData":{"text":"[08:56:11][INFO]  FDA-approved drugs with a carboxylic acid: 44 \/ 200 (22%)\n","truncated":false}}
%---
%[output:4d631472]
%   data: {"dataType":"text","outputData":{"text":"[08:56:11][INFO]    examples: OFLOXACIN, NALIDIXIC ACID, INDOMETHACIN, SULBACTAM, TAZOBACTAM\n","truncated":false}}
%---
%[output:7a107f96]
%   data: {"dataType":"text","outputData":{"text":"[08:56:11][INFO]  --- F05 | Section 5: PAINS  [Foundation L1] ---\n","truncated":false}}
%---
%[output:0b491baf]
%   data: {"dataType":"text","outputData":{"text":"[08:56:12][INFO]  pains: 2 \/ 4 row(s) have PAINS alerts\n","truncated":false}}
%---
%[output:93df777a]
%   data: {"dataType":"text","outputData":{"text":"      Name       HasPains                 Alerts             \n    _________    ________    ________________________________\n\n    \"ethanol\"     false      \"\"                              \n    \"quinone\"     true       \"quinone_D(2), imine_one_A(321)\"\n    \"azo\"         true       \"azo_A(324)\"                    \n    \"aspirin\"     false      \"\"                              \n\n","truncated":false}}
%---
%[output:625456ee]
%   data: {"dataType":"text","outputData":{"text":"[08:56:12][INFO]  Check 4: the quinone and the azo compound are detected; ethanol and aspirin are not\n","truncated":false}}
%---
%[output:0b338e0a]
%   data: {"dataType":"text","outputData":{"text":"[08:57:17][INFO]  pains: 16 \/ 200 row(s) have PAINS alerts\n","truncated":false}}
%---
%[output:5b38f46f]
%   data: {"dataType":"text","outputData":{"text":"[08:57:17][INFO]  Of 200 FDA-approved drugs, 16 raise a PAINS alert (8%)\n","truncated":false}}
%---
%[output:64c30e28]
%   data: {"dataType":"text","outputData":{"text":"[08:57:17][INFO]  --- F05 | Section 6: Summary  [Foundation L1] ---\n","truncated":false}}
%---
%[output:906f4689]
%   data: {"dataType":"text","outputData":{"text":"[08:57:17][INFO]  1. SMARTS is a pattern that writes a class of molecules. Short patterns also match other groups, so add conditions to make them precise.\n","truncated":false}}
%---
%[output:420c4c54]
%   data: {"dataType":"text","outputData":{"text":"[08:57:17][INFO]  2. Check results twice: against answers written by hand and against another definition (Fragments). Read disagreements as differences in definition.\n","truncated":false}}
%---
%[output:83b8a069]
%   data: {"dataType":"text","outputData":{"text":"[08:57:17][INFO]  3. Pass a cell array of molecules to test them all at once. For many molecules this is faster than a loop.\n","truncated":false}}
%---
%[output:367cbdb7]
%   data: {"dataType":"text","outputData":{"text":"[08:57:17][INFO]  4. emk.filter.pains adds PAINS to a table. An alert is a mark saying 'handle with care'.\n","truncated":false}}
%---
