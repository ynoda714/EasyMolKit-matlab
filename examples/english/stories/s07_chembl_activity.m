%[text] # S07: Get bioactivity data from ChEMBL
%[text] EasyMolKit applied stories -- layer 2
%[text] Story: you are a graduate student in a computational drug discovery laboratory. Your supervisor asked you to use the public bioactivity database ChEMBL to survey the known inhibitors of EGFR (epidermal growth factor receptor).
%[text] EGFR is a receptor tyrosine kinase overexpressed in solid tumors such as non-small cell lung cancer (NSCLC). Since 2003 the FDA has approved several small-molecule EGFR inhibitors:
%[text] - gefitinib (Iressa, 2003, 1st generation)
%[text] - erlotinib (Tarceva, 2004, 1st generation)
%[text] - afatinib (Gilotrif, 2013, 2nd generation, covalent)
%[text] - osimertinib (Tagrisso, 2015, 3rd generation, T790M selective) \
%[text] **Your tasks:**
%[text] 1. Find EGFR in ChEMBL and confirm the target identifier.
%[text] 2. Get 50 IC50 bioactivity records for EGFR.
%[text] 3. Look at the IC50 distribution and understand the units of potency.
%[text] 4. Filter the highly active inhibitors (IC50 \<= 100 nM).
%[text] 5. Save the set of actives to an SDF file.
%[text] 6. Rank the actives by similarity screening against erlotinib.
%[text] 7. Visualize the top hit and compare with another query compound. \
%[text] Learning goals
%[text] - Search ChEMBL protein targets with `emk.db.searchChemblTarget`
%[text] - Download IC50 bioactivity data with `emk.db.getChemblActivity`
%[text] - Understand activity units (nM) and potency thresholds in drug discovery
%[text] - Link bioactivity data with structural similarity analysis
%[text] - Export a curated compound set with `emk.io.writeSdf` \
%[text] Prerequisites
%[text] - F03 (fingerprints) and F04 (similarity) completed
%[text] - Recommended: the similarity search of F04 (the former S04 virtual screening was merged into F04) and S06 (PubChem search)
%[text] - No extra toolbox (MATLAB only)
%[text] - Internet connection required (ChEMBL REST API) \
%[text] **Estimated time:** 30 to 45 minutes
%[text] Data: no local data file is needed. Compounds are retrieved in real time from: ChEMBL REST API  https://www.ebi.ac.uk/chembl/api/data/
%[text] Reference: Mendez D et al. (2019) ChEMBL: towards direct deposition of bioassay data. Nucleic Acids Res 47:D930-D940. doi:10.1093/nar/gky1075
%[text] Paez JG et al. (2004) EGFR mutations in lung cancer: correlation with clinical response to gefitinib therapy. Science 304:1497-1500. doi:10.1126/science.1099314
%[text] Yun CH et al. (2008) The T790M mutation in EGFR kinase causes drug resistance by increasing the affinity for ATP. Proc Natl Acad Sci USA 105:2070-2075. doi:10.1073/pnas.0709662105
%[text] Willett P (2006) Similarity-based virtual screening using 2D fingerprints. Drug Discov Today 11:1046-1053. doi:10.1016/j.drudis.2006.10.005
%[text] Note: this story sends queries to the live ChEMBL REST API and needs an internet connection. Results may differ slightly as the ChEMBL database is updated.
%[text] **How to run:** run one section at a time with Ctrl+Enter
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
logSection("S07", "Section 0: Setup", "Stories L2"); %[output:2bd66617]
emk.setup.initPython(); %[output:5f22584c]
%[text] Warm up the Python/RDKit process before the main run
mol_warmup = emk.mol.fromSmiles("C");   % methane -- lightweight
clear mol_warmup;
logInfo("S07: setup complete"); %[output:094a45e5]
%%
%[text] ## Section 1: The target -- EGFR in oncology drug discovery
logSection("S07", "Section 1: The target -- EGFR in oncology drug discovery", "Stories L2"); %[output:9adab2ae]
%[text] **Concept:** protein kinase targets and the success story of EGFR. EGFR (gene: EGFR, also called erbB1 or HER1) is a transmembrane receptor tyrosine kinase. When a ligand (EGF or TGF-alpha) binds, EGFR dimerizes and autophosphorylates, starting signaling for cell growth, survival and migration.
%[text] Activating mutations of EGFR (exon 19 deletion, L858R point mutation) lock the kinase in a permanently active state and cause uncontrolled tumor growth in about 15% of NSCLC patients (more frequent in East Asians, women and non-smokers).
%[text] The active site of the EGFR kinase binds ATP. Small-molecule inhibitors either compete with ATP or form a covalent bond with Cys797:
%[text] **1st generation (reversible):** erlotinib, gefitinib -- sensitive for wild-type EGFR and exon 19 deletion / L858R mutations -- resistance arises through the T790M "gatekeeper" mutation
%[text] **2nd generation (irreversible covalent):** afatinib, dacomitinib -- covalent bond with Cys797; partly overcomes T790M
%[text] **3rd generation (T790M selective):** osimertinib
%[text] - designed for T790M
%[text] - mutation selective
%[text] - now the first-line standard of care for EGFR-mutant NSCLC \
%[text] **Why ChEMBL is useful:** ChEMBL (European Bioinformatics Institute, EMBL-EBI) is a manually curated database of bioactive drug-like small molecules extracted from peer-reviewed journals. As of 2024 it held: \>2.4 million compounds, \>20 million bioactivity measurements, \>15,000 protein targets
%[text] EGFR (ChEMBL ID: CHEMBL203) has thousands of IC50 values from published biochemical assays, an ideal data set for computational analysis.
%[text] **Activity measure:** IC50. IC50 = the concentration of a compound that inhibits 50% of the target activity. The lower the IC50, the stronger the inhibition. Unit: nM (nanomolar).
%[text] **Guides in drug discovery:**
%[text] - IC50 \<= 100 nM --\> high activity (hit/lead quality)
%[text] - IC50 100 to 1000 nM --\> moderate activity
%[text] - IC50 \> 1000 nM --\> weak or inactive (the 1 uM boundary)
%[text] - IC50 \> 10000 nM --\> inactive (a 10 uM threshold is also used) \
EGFR_NAME   = "EGFR";
ERLOTINIB_SMILES = "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1";
ERLOTINIB_NAME   = "Erlotinib";
logInfo("Story target: %s", EGFR_NAME); %[output:42ecb407]
logInfo("Reference compound: %s", ERLOTINIB_NAME); %[output:56bddc36]
logInfo("  SMILES: %s", ERLOTINIB_SMILES); %[output:3f0ea1eb]
%[text] **How to read:** IC50 is the half-maximal inhibitory concentration, in nM. The lower the IC50, the lower the concentration at which 50% inhibition is reached, so the more potent the compound.
%[text] The SMILES of erlotinib (a 1st-generation EGFR inhibitor) shows these features: (a) an alkyne group (-C\#C-): a pharmacophore involved in binding to the back pocket of EGFR. (b) A quinazoline core (a bicycle with two nitrogens): binds the hinge region. (c) Two methoxyethoxy chains (-OCCOC-): determine water solubility and selectivity.
%%
%[text] ## Section 2: Search for EGFR in ChEMBL
logSection("S07", "Section 2: Search for EGFR in ChEMBL", "Stories L2"); %[output:547194ee]
%[text] **Concept:** ChEMBL target identifiers.
%[text] Every protein target in ChEMBL has a stable unique identifier of the form CHEMBL{number}. Major drug targets:
%[text] - `CHEMBL203` -- EGFR (human)
%[text] - `CHEMBL230` -- cyclooxygenase-2 / COX-2 (human)
%[text] - `CHEMBL279` -- VEGFR2 / KDR (human)
%[text] - `CHEMBL3736` -- ACE2 / angiotensin-converting enzyme 2 (human) \
%[text] The ChEMBL target endpoint returns target IDs programmatically by a substring search of the preferred name.
logInfo("Searching ChEMBL for the EGFR target..."); %[output:79bd1129]
targetTbl = emk.db.searchChemblTarget( ... %[output:group:9e8a79c4] %[output:94969be1]
    "Epidermal growth factor receptor", ... %[output:94969be1]
    TargetType="SINGLE PROTEIN", MaxRows=5); %[output:group:9e8a79c4] %[output:94969be1]
logInfo("ChEMBL target search result:"); %[output:60281837]
disp(targetTbl(:, ["TargetChEMBLID","PreferredName","Organism"])); %[output:8d701f1e]
%[text] Confirm that CHEMBL203 is human EGFR.
%[text] The row with Organism == "Homo sapiens" is the target we want.
humanIdx = find(targetTbl.Organism == "Homo sapiens", 1, "first");
if isempty(humanIdx) %[output:group:4db9a629]
    % fallback: use the known ChEMBL ID directly.
    logWarn("Human EGFR not found in the results; using CHEMBL203 directly");
    EGFR_CHEMBL_ID = "CHEMBL203";
else
    EGFR_CHEMBL_ID = targetTbl.TargetChEMBLID(humanIdx);
    logInfo("EGFR target confirmed: %s (%s, %s)", ... %[output:9c759c9d]
        EGFR_CHEMBL_ID, ... %[output:9c759c9d]
        targetTbl.PreferredName(humanIdx), ... %[output:9c759c9d]
        targetTbl.Organism(humanIdx)); %[output:9c759c9d]
end %[output:group:4db9a629]
%[text] **How to read:** the ChEMBL target ID of EGFR is CHEMBL203. The search returns several EGFR entries because ChEMBL holds targets of several species such as human, mouse and rat; the human (Homo sapiens) entry has the most bioactivities and is the therapeutically important one.
%[text] Other targets can be searched with searchChemblTarget too (for example, human COX-2 is CHEMBL230).
%%
%[text] ## Section 3: Download IC50 bioactivity data for EGFR
logSection("S07", "Section 3: Download IC50 bioactivity data for EGFR", "Stories L2"); %[output:78a412cf]
%[text] **Concept:** the ChEMBL activity endpoint. It returns measured bioactivity data for a given protein target. Each record (activity) has:
%[text] - the tested compound (ChEMBL ID + SMILES)
%[text] - the assay type (biochemical, cell-based and so on)
%[text] - the measurement: type (IC50, Ki, EC50 and so on), value, unit, relation \
%[text] **Kinds of relation:**
%[text] - `"="` -- an exact measurement (e.g. IC50 = 5.2 nM)
%[text] - `"<"` -- an upper bound (e.g. IC50 \< 1000 nM, the compound is active)
%[text] - `">"` -- a lower bound (e.g. IC50 \> 10000 nM, the compound is inactive) \
%[text] getChemblActivity keeps only the "=" relation (exact measurements) and returns only rows in nM with a valid canonical SMILES.
%[text] ChEMBL holds \>5,000 IC50 records for EGFR. This lesson gets 50 of them.
logInfo("Getting EGFR IC50 data from ChEMBL (at most 50)..."); %[output:0f284a81]
actTbl = emk.db.getChemblActivity(EGFR_CHEMBL_ID, ... %[output:group:2334d604] %[output:4fcf51dc]
    ActivityType="IC50", MaxRows=50); %[output:group:2334d604] %[output:4fcf51dc]
logInfo("Activity data set: IC50 data for %d compounds", height(actTbl)); %[output:1271b6a7]
logInfo("Columns: %s", strjoin(actTbl.Properties.VariableNames, ", ")); %[output:136baf6b]
logInfo("IC50 statistics (nM):"); %[output:7f7b103c]
logInfo("  Minimum : %.1f nM", min(actTbl.Value_nM)); %[output:80d389e1]
logInfo("  Median  : %.1f nM", median(actTbl.Value_nM)); %[output:43e9c069]
logInfo("  Maximum : %.1f nM", max(actTbl.Value_nM)); %[output:431ccd06]
%[text] Show the first few rows
disp(actTbl(1:min(5, height(actTbl)), ... %[output:group:2c0dc986] %[output:0db459e7]
    ["MoleculeChEMBLID","Name","Value_nM"])); %[output:group:2c0dc986] %[output:0db459e7]
%[text] **How to read:** Ki can be retrieved instead of IC50 (ActivityType="Ki"). Ki (inhibition constant) is a thermodynamic measure of binding affinity, IC50 a functional measure; both are in nM.
%%
%[text] ## Section 4: Look at the IC50 distribution
logSection("S07", "Section 4: Look at the IC50 distribution", "Stories L2"); %[output:49365554]
%[text] **Concept:** potency distributions and thinking on a log scale.
%[text] IC50 values in drug discovery span many orders of magnitude:
%[text] - sub-nM (\<1 nM) -- extremely potent (antibodies, covalent inhibitors)
%[text] - 1 to 10 nM -- very potent (lead-optimized drugs)
%[text] - 10 to 100 nM -- potent (lead quality)
%[text] - 100 to 1000 nM -- moderate (hit quality)
%[text] - \>1000 nM (\>1 uM) -- weak (only a starting point)
%[text] - \>10000 nM (\>10 uM) -- inactive \
%[text] **Naming convention:** in this lesson the top three (IC50 \<= 100 nM) are together called "high activity" and used for the counts in Sections 1 and 4 and the filtering in Section 5. The six names above are used only when a finer distinction is needed.
%[text] Because the range is so wide, medicinal chemists work in -log10(IC50) space (pIC50): pIC50 = -log10(IC50 in mol/L) = -log10(IC50\_nM \* 1e-9) = 9 - log10(IC50\_nM)
%[text] **The higher the pIC50, the more potent:**
%[text] - pIC50 \> 7 (IC50 \< 100 nM) -- high activity (the filtering criterion of this lesson)
%[text] - pIC50 \> 8 (IC50 \< 10 nM) -- very potent
%[text] - pIC50 \> 9 (IC50 \< 1 nM) -- extremely potent \
%[text] Calculate pIC50
pIC50 = 9 - log10(actTbl.Value_nM);
actTbl.pIC50 = pIC50;
logInfo("pIC50 statistics:"); %[output:418840fe]
logInfo("  Minimum : %.2f (IC50 = %.1f nM)", min(pIC50), max(actTbl.Value_nM)); %[output:45f5f9ff]
logInfo("  Median  : %.2f (IC50 = %.1f nM)", median(pIC50), median(actTbl.Value_nM)); %[output:28f7ae4d]
logInfo("  Maximum : %.2f (IC50 = %.1f nM)", max(pIC50), min(actTbl.Value_nM)); %[output:4e6e5195]
%[text] Number of compounds per potency class
nHigh    = sum(actTbl.Value_nM <= 100);
nMod     = sum(actTbl.Value_nM > 100  & actTbl.Value_nM <= 1000);
nWeak    = sum(actTbl.Value_nM > 1000);
logInfo("Potency distribution:"); %[output:19508d13]
logInfo("  High activity   (IC50 <= 100 nM)    : %d", nHigh); %[output:3608f389]
logInfo("  Moderate        (100 < IC50 <= 1000): %d", nMod); %[output:3063648d]
logInfo("  Weak / inactive (IC50 > 1000 nM)    : %d", nWeak); %[output:7ac9b7e7]
%[text] Histogram of the pIC50 values (no toolbox needed)
figure("Name", "EGFR IC50 distribution", "Position", [100 100 580 420]); %[output:97ef6353]
histogram(pIC50, 10, "FaceColor", [0.2 0.5 0.8]); %[output:97ef6353]
xlabel("pIC50  (-log_{10}[IC50 in M])"); %[output:97ef6353]
ylabel("Number of compounds"); %[output:97ef6353]
title(sprintf("EGFR IC50 distribution  (n=%d, from ChEMBL)", height(actTbl))); %[output:97ef6353]
xline(7, "r--", "LineWidth", 1.5, "Label", "pIC50=7 (100 nM)"); %[output:97ef6353]
xline(8, "g--", "LineWidth", 1.5, "Label", "pIC50=8 (10 nM)"); %[output:97ef6353]
grid on; %[output:97ef6353]
%[text] **How to read:** pIC50 = 9 - log10(IC50 \[nM\]). The IC50 of erlotinib against wild-type EGFR, about 2 nM, gives pIC50 = 9 - 0.301 = 8.70, very potent.
%[text] ChEMBL IC50 data report both strong and weak compounds of the same series, so the distribution is close to log-normal and tends to have a shape with few extremely potent compounds and many moderate ones, with a right tail.
%[text] Plotting raw IC50 on a linear scale squashes the small values together and hides the differences. With pIC50 (logarithmic) the distribution spreads out and differences among potent compounds become visible. This is why medicinal chemists prefer a log scale.
%%
%[text] ## Section 5: Filter the highly active compounds (IC50 \<= 100 nM)
logSection("S07", "Section 5: Filter the highly active compounds (IC50 <= 100 nM)", "Stories L2"); %[output:3edf40c1]
%[text] **Concept:** setting an activity cutoff. In real drug discovery, the "activity cutoff" decides which compounds are followed up as "hits". Common cutoffs for enzyme inhibition (IC50):
%[text] - **Primary screening cutoff:** IC50 \< 10 uM (10,000 nM)
%[text] - **Hit-to-lead cutoff:** IC50 \< 1 uM (1,000 nM)
%[text] - **Lead optimization target:** IC50 \< 100 nM
%[text] - **Clinical candidate (ATP-competitive):** IC50 \< 10 nM \
%[text] Here IC50 \<= 100 nM is the criterion for high-quality leads. getChemblActivity can apply this filter at query time with MinActivity\_nM, but here it is applied after downloading to show the workflow.
IC50_CUTOFF_NM = 100;
activeMask = actTbl.Value_nM <= IC50_CUTOFF_NM;
activeTbl  = actTbl(activeMask, :);
logInfo("Activity cutoff: IC50 <= %.0f nM", IC50_CUTOFF_NM); %[output:96b83195]
logInfo("Active compounds: %d / %d", height(activeTbl), height(actTbl)); %[output:6e6dd154]
%[text] Sort by ascending IC50 (the most potent first)
activeTbl = sortrows(activeTbl, "Value_nM", "ascend");
logInfo("Top 5 EGFR inhibitors (by IC50):"); %[output:8b31d21e]
disp(activeTbl(1:min(5, height(activeTbl)), ... %[output:group:8e47fd25] %[output:3aa052c8]
    ["MoleculeChEMBLID","Name","Value_nM","pIC50"])); %[output:group:8e47fd25] %[output:3aa052c8]
%%
%[text] ## Section 6: Save the actives to SDF
logSection("S07", "Section 6: Save the actives to SDF", "Stories L2"); %[output:35a2a091]
%[text] **Concept:** the SDF (structure-data file) format. SDF is the industry standard format that stores chemical structures together with metadata.
%[text] Each "record" has:
%[text] - a MOL block (connection table: atoms, bonds, coordinates)
%[text] - optional data fields (key-value pairs); records are separated by `$$$$` \
%[text] SDF files are recognized by all major chemistry tools: ChemDraw, Schrodinger Maestro, OpenBabel, RDKit, MOE, KNIME, ...
%[text] Saving a hit set as SDF is the standard handover: computational chemist --\> SDF --\> medicinal chemist (synthesis prioritization or vendor ordering)
if height(activeTbl) == 0 %[output:group:0ca5217e]
    logWarn("No active compound to save -- skipping the SDF export");
else
    % Convert the SMILES of the actives to RDKit Mol objects.
    logInfo("Converting %d active compounds...", height(activeTbl)); %[output:89a160c1]
    validMols = {};
    validIdx  = [];
    for i = 1:height(activeTbl)
        smi = activeTbl.SMILES(i);
        if ~emk.mol.isValid(smi)
            logWarn("  [%d] skipped because of invalid SMILES: %s", i, smi);
            continue;
        end
        mol = emk.mol.fromSmiles(smi);
        validMols{end+1} = mol; %#ok<AGROW>
        validIdx(end+1)  = i;   %#ok<AGROW>
    end
    logInfo("Converted: %d / %d", numel(validMols), height(activeTbl)); %[output:57e9007f]
    if numel(validMols) > 0
        runDir  = makeRunDir("Prefix", "s07_egfr");
        sdfPath = fullfile(runDir, "egfr_actives.sdf");
        emk.io.writeSdf(validMols, sdfPath); %[output:3d6b2d96]
        logInfo("Saved %d active compounds: %s", numel(validMols), sdfPath); %[output:19742a29]
        % Save the metadata as CSV next to the SDF
        csvPath = fullfile(runDir, "egfr_actives_metadata.csv");
        writetable(activeTbl(validIdx, :), csvPath);
        logInfo("Metadata CSV saved: %s", csvPath); %[output:712d47cd]
    end
end %[output:group:0ca5217e]
%[text] **How to read an SDF file:** a MOL block ends with "M  END" and records are separated by "$$$$".
%[text] RDKit generates 2D coordinates automatically when writing SDF. The number of records can be checked by counting the lines containing "$$$$".
%%
%[text] ## Section 7: Similarity screening against erlotinib
logSection("S07", "Section 7: Similarity screening against erlotinib", "Stories L2"); %[output:31f25953]
%[text] **Concept:** similarity-guided hit selection. Once we have a set of actives from ChEMBL, we can ask: "which of these actives is structurally closest to the approved drug (erlotinib)?"
%[text] **Being structurally close to an approved drug is generally an advantage:**
%[text] - the scaffold has a proven safety record (no major off-target toxicity)
%[text] - the SAR (structure-activity relationship) is already well understood
%[text] - synthesis is often easier (analog strategy) \
%[text] We calculate ECFP4 (Morgan radius=2, 2048 bits) fingerprints and rank all actives by Tanimoto similarity to erlotinib.
%[text] ECFP4 captures the local chemical environment within 2 bonds of each atom. This lesson uses T \> 0.4, as in the code below, as a guide for "sharing scaffold features" (a guide within this lesson; table in docs/cookbook.md). For the same scaffold, Tanimoto approaches 1.0. (Rogers & Hahn, 2010)
if ~exist("validMols", "var") || numel(validMols) == 0 %[output:group:2276189a]
    logWarn("There is no valid active mol -- run Section 6 first");
else
    logInfo("Running similarity screening against %s...", ERLOTINIB_NAME); %[output:4d060767]
    % calculate the query fingerprint (erlotinib)
    mol_erl = emk.mol.fromSmiles(ERLOTINIB_SMILES);
    fp_erl  = emk.fingerprint.morgan(mol_erl, Radius=2, NBits=2048);
    % calculate the fingerprints of all actives
    logInfo("Calculating ECFP4 fingerprints of %d actives...", numel(validMols)); %[output:44508c51]
    dbFps = cell(1, numel(validMols));
    for i = 1:numel(validMols)
        dbFps{i} = emk.fingerprint.morgan(validMols{i}, Radius=2, NBits=2048);
        logProgress(i, numel(validMols), "Fingerprints"); %[output:05726a99]
    end
    % rank by Tanimoto similarity to erlotinib
    rankResult = emk.similarity.rankBy(fp_erl, dbFps, Inf, Metric="tanimoto");
    % build the result table
    rankedIdx    = rankResult.Indices;
    rankedScores = rankResult.Scores;
    nRanked      = numel(rankedIdx);
    metaTbl = activeTbl(validIdx, :);
    rankTbl = table( ...
        (1:nRanked)', ...
        metaTbl.MoleculeChEMBLID(rankedIdx(:)), ...
        metaTbl.Name(rankedIdx(:)), ...
        metaTbl.Value_nM(rankedIdx(:)), ...
        rankedScores(:), ...
        VariableNames=["Rank","ChEMBLID","Name","IC50_nM","Tanimoto_Erlotinib"]);
    logInfo("Top 10 actives most similar to erlotinib (Tanimoto, ECFP4):"); %[output:2fdd0dc2]
    disp(rankTbl(1:min(10, nRanked), :)); %[output:3ca8e256]
    logInfo("Tanimoto score statistics:"); %[output:18427993]
    logInfo("  Maximum : %.3f", max(rankedScores)); %[output:038c592a]
    logInfo("  Median  : %.3f", median(rankedScores)); %[output:8f28c3cc]
    logInfo("  Minimum : %.3f", min(rankedScores)); %[output:0d640fd4]
    % number of compounds with Tanimoto > 0.4 (scaffold similarity threshold)
    nSimilar = sum(rankedScores > 0.4);
    logInfo("Tanimoto > 0.4 to erlotinib: %d / %d", nSimilar, nRanked); %[output:1f752b99]
    % visualize the structure of the top hit
    logInfo("Visualizing the top hit: %s (IC50 = %.1f nM, Tanimoto = %.3f)", ... %[output:9505ab66]
        metaTbl.MoleculeChEMBLID(rankedIdx(1)), ... %[output:9505ab66]
        metaTbl.Value_nM(rankedIdx(1)), ... %[output:9505ab66]
        rankedScores(1)); %[output:9505ab66]
    emk.viz.draw2d(validMols{rankedIdx(1)}, ... %[output:8ce26279]
        Title=sprintf("%s  IC50=%.1f nM  Tan=%.3f", ... %[output:8ce26279]
            metaTbl.MoleculeChEMBLID(rankedIdx(1)), ... %[output:8ce26279]
            metaTbl.Value_nM(rankedIdx(1)), ... %[output:8ce26279]
            rankedScores(1))); %[output:8ce26279]
end %[output:group:2276189a]
%[text] **How to read:** if the compound most similar to erlotinib has a Tanimoto score above 0.7, its structure is very close. The top compounds can be looked up in ChEMBL by their ChEMBL ID.
%[text] Ranking the same active set with another query (such as gefitinib) and comparing the top entries shows the chemical diversity of EGFR inhibitors.
%%
%[text] ## Section 8: Summary and key points
logSection("S07", "Section 8: Summary and key points", "Stories L2"); %[output:6816e0f6]
%[text] **What was done in this story:**
%[text] 1\. Identified EGFR (CHEMBL203) in the ChEMBL target database with `emk.db.searchChemblTarget`.
%[text] 2\. Downloaded 50 IC50 records of EGFR from the peer-reviewed literature in ChEMBL with `emk.db.getChemblActivity`.
%[text] 3\. Looked at the IC50 distribution and converted it to pIC50 for log-scale analysis. Learned potency thresholds in drug discovery.
%[text] 4\. Selected high-quality leads with the activity cutoff IC50 \<= 100 nM.
%[text] 5\. Saved the set of actives to an SDF file with `emk.io.writeSdf` (the industry standard format for exchanging chemical structures).
%[text] 6\. Calculated ECFP4 fingerprints and ranked the actives by Tanimoto similarity to erlotinib (a ligand-based hit selection strategy).
%[text] **Key concepts introduced:**
%[text] - ChEMBL: a curated bioactivity database of drug-like small molecules
%[text] - IC50 / pIC50: measures of potency and thinking on a log scale
%[text] - Choosing activity cutoffs in drug discovery
%[text] - The SDF format for exchanging chemical structures
%[text] - Ligand-based hit selection by structural similarity \
%[text] **Next steps:**
%[text] - F04 similarity search: a full LBVS campaign against an FDA drug library
%[text] - A01 chemical space mapping: visualize the diversity of EGFR inhibitors with PCA
%[text] - A03 QSAR regression: build a pIC50 prediction model from descriptors \
logInfo("S07 complete -- EGFR bioactivity analysis finished."); %[output:9cbc8b50]
if exist("runDir", "var") %[output:group:7e756312]
    logInfo("Files saved in: %s", runDir); %[output:0823825d]
end %[output:group:7e756312]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:2bd66617]
%   data: {"dataType":"text","outputData":{"text":"[09:43:32][INFO]  --- S07 | Section 0: Setup  [Stories L2] ---\n","truncated":false}}
%---
%[output:5f22584c]
%   data: {"dataType":"text","outputData":{"text":"[09:43:32][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:094a45e5]
%   data: {"dataType":"text","outputData":{"text":"[09:43:32][INFO]  S07: setup complete\n","truncated":false}}
%---
%[output:9adab2ae]
%   data: {"dataType":"text","outputData":{"text":"[09:43:32][INFO]  --- S07 | Section 1: The target -- EGFR in oncology drug discovery  [Stories L2] ---\n","truncated":false}}
%---
%[output:42ecb407]
%   data: {"dataType":"text","outputData":{"text":"[09:43:32][INFO]  Story target: EGFR\n","truncated":false}}
%---
%[output:56bddc36]
%   data: {"dataType":"text","outputData":{"text":"[09:43:32][INFO]  Reference compound: Erlotinib\n","truncated":false}}
%---
%[output:3f0ea1eb]
%   data: {"dataType":"text","outputData":{"text":"[09:43:32][INFO]    SMILES: C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1\n","truncated":false}}
%---
%[output:547194ee]
%   data: {"dataType":"text","outputData":{"text":"[09:43:32][INFO]  --- S07 | Section 2: Search for EGFR in ChEMBL  [Stories L2] ---\n","truncated":false}}
%---
%[output:79bd1129]
%   data: {"dataType":"text","outputData":{"text":"[09:43:32][INFO]  Searching ChEMBL for the EGFR target...\n","truncated":false}}
%---
%[output:94969be1]
%   data: {"dataType":"text","outputData":{"text":"[09:43:32][INFO]  searchChemblTarget: query='Epidermal growth factor receptor', TargetType='SINGLE PROTEIN'\n[09:43:34][INFO]  searchChemblTarget: found 3 target(s)\n","truncated":false}}
%---
%[output:60281837]
%   data: {"dataType":"text","outputData":{"text":"[09:43:34][INFO]  ChEMBL target search result:\n","truncated":false}}
%---
%[output:8d701f1e]
%   data: {"dataType":"text","outputData":{"text":"    TargetChEMBLID                      PreferredName                        Organism   \n    _______________    _______________________________________________    ______________\n\n    \"CHEMBL203\"        \"Epidermal growth factor receptor\"                 \"Homo sapiens\"\n    \"CHEMBL3608\"       \"Epidermal growth factor receptor\"                 \"Mus musculus\"\n    \"CHEMBL4295760\"    \"Epidermal growth factor receptor substrate 15\"    \"Homo sapiens\"\n\n","truncated":false}}
%---
%[output:9c759c9d]
%   data: {"dataType":"text","outputData":{"text":"[09:43:34][INFO]  EGFR target confirmed: CHEMBL203 (Epidermal growth factor receptor, Homo sapiens)\n","truncated":false}}
%---
%[output:78a412cf]
%   data: {"dataType":"text","outputData":{"text":"[09:43:34][INFO]  --- S07 | Section 3: Download IC50 bioactivity data for EGFR  [Stories L2] ---\n","truncated":false}}
%---
%[output:0f284a81]
%   data: {"dataType":"text","outputData":{"text":"[09:43:34][INFO]  Getting EGFR IC50 data from ChEMBL (at most 50)...\n","truncated":false}}
%---
%[output:4fcf51dc]
%   data: {"dataType":"text","outputData":{"text":"[09:43:34][INFO]  getChemblActivity: target=CHEMBL203, type=IC50, maxRows=50\n[09:43:35][INFO]  getChemblActivity: received 50 raw activity records\n[09:43:35][INFO]  getChemblActivity: returning 50 records (of 50 raw)\n","truncated":false}}
%---
%[output:1271b6a7]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  Activity data set: IC50 data for 50 compounds\n","truncated":false}}
%---
%[output:136baf6b]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  Columns: MoleculeChEMBLID, Name, SMILES, ActivityType, Value_nM\n","truncated":false}}
%---
%[output:7f7b103c]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  IC50 statistics (nM):\n","truncated":false}}
%---
%[output:80d389e1]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]    Minimum : 0.5 nM\n","truncated":false}}
%---
%[output:43e9c069]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]    Median  : 8650.0 nM\n","truncated":false}}
%---
%[output:431ccd06]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]    Maximum : 3000000.0 nM\n","truncated":false}}
%---
%[output:0db459e7]
%   data: {"dataType":"text","outputData":{"text":"    MoleculeChEMBLID    Name    Value_nM\n    ________________    ____    ________\n\n     \"CHEMBL68920\"       \"\"         41  \n     \"CHEMBL68920\"       \"\"        300  \n     \"CHEMBL68920\"       \"\"       7820  \n     \"CHEMBL69960\"       \"\"        170  \n     \"CHEMBL69960\"       \"\"         40  \n\n","truncated":false}}
%---
%[output:49365554]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  --- S07 | Section 4: Look at the IC50 distribution  [Stories L2] ---\n","truncated":false}}
%---
%[output:418840fe]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  pIC50 statistics:\n","truncated":false}}
%---
%[output:45f5f9ff]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]    Minimum : 2.52 (IC50 = 3000000.0 nM)\n","truncated":false}}
%---
%[output:28f7ae4d]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]    Median  : 5.06 (IC50 = 8650.0 nM)\n","truncated":false}}
%---
%[output:4e6e5195]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]    Maximum : 9.35 (IC50 = 0.5 nM)\n","truncated":false}}
%---
%[output:19508d13]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  Potency distribution:\n","truncated":false}}
%---
%[output:3608f389]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]    High activity   (IC50 <= 100 nM)    : 9\n","truncated":false}}
%---
%[output:3063648d]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]    Moderate        (100 < IC50 <= 1000): 9\n","truncated":false}}
%---
%[output:7ac9b7e7]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]    Weak \/ inactive (IC50 > 1000 nM)    : 32\n","truncated":false}}
%---
%[output:97ef6353]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAkQAAAGkCAYAAADQTDpFAAAQAElEQVR4Aeycf2wd2XXfr\/goUhRsVHUtcZndVLSyNg0jbtZroySKhEZVNLYRpEiB7h+rVSwFoI10q4XaSKrRQsjGCJs\/Qm0DNEIbIA8JhApMChgFirTwH4EFBEELBBvU2KR1w\/yhVhBjicom\/SNLUr+Z933iXV0OZ96bmTc\/7tz5eHl47z333HvP+Zx5MyfzqIzt8D8IQAACEIAABCDQcgJjhv9BAAIQgAAEgidAgBAYTICCaDAfZiEAAQhAAAIQaAEBCqIWJJkQIdAGAsQIAQhAYBQCFESj0GMtBCAAAQhAAAJBEKAgCiKNbQiCGCEAAQhAAALlEaAgKo8tO0MAAhCAAAQg0BAC3hREDeGFmxCAAAQgAAEIBEiAgijApBISBCAAAQh4SwDHPCVAQeRpYnALAhCAAAQgAIHqCFAQVceakyAAgTYQIEYIQKCRBCiIGpk2nIYABCAAAQhAoEgCFERF0mSvNhAgRghAAAIQCJAABVGASSUkCEAAAhCAAASyEaAgivJiDAEIQAACEIBA6whQELUu5QQMAQhAAAIQMAYGewlQEO3lwQgCEGg4gRMnTjQ8AtyPEiCnUSKMyyBAQVQGVfYsjYBujHHiHhidHzRnbWVj+9FWc3Hi2tl5V6e+1avVOE40Z8XO23GaVmusndu3uryt3cu2efdx1xW5l7tv0X35GSfuOXbe1aXpa10au9Ft9u6gc11xZ6V3x25fc3EiG+nVJomdVxsndp3mbJ8WAnURoCCqizzn5iZw8+ZNExW7mW6s0Tnp7Lza6LzG0kvUj0p0vewksnNb2UnninSyseLO2b6dk63VqW\/1Rbdl7u36WtU50TPF0NXl7WufqNi9FJudU9\/qh7Wy1bphdkXP23N1thXp0p5j17itXZu0T1TvrrX9qI3dM9rKPq1tdC1jCKQlQEGUlhR23hPQDVM3zqij0mkuqi9yrP11TnRP6TQX1UfHspGt1asvnR3HtXE6rYvT59EVuZc9v4w97d5ZW\/GNk2H7aI0bh\/rSDVtX17x8k4\/R86XTXFTPGAJtJUBB1NbMtyxu3fzrCtk9Ww8gK6P4Y\/dQ6+7jjtW3Ym00Vl+txPZta3V2rFYivRWNJRqrdcXq3Nb2ZRfta2xF8xKNbau+ROM8YteqtWL3UV7ixM5be7VWN0pr94lrrU77q++KdBLpbGv7cWPp0orid221rxVXP6ivPbTGtdFYeldHHwK+E6Ag8jZDOJZEQDdbV7LauWvVd9drHJUib+zay4rOcc9O29c6u4fauHVRG41lZ+3VSqSTaF5jicZRkd6KbKPz0bFspVMrUd8V7SG9K9JZG\/WT5qxN2jbvXkWdb\/3UfurbVn3Xt+hYdhLZaE6ivnQS9SXqS9SXTV7Reu1jRWO7l\/quWH2W1l1v+zoryx7YQqBMAhREZdJl71II6CbqStIhSTauXn13vcZWpFdf7Siim7\/WR\/fS2M5pvkiJ7q3xoP2HzQ9aW8Zckf4k7SX2caJ4oms0lq3mihTtm2W\/qH10nGUv2boxDdpLc65obVZx19u+e37W\/bAPiIAnoVAQeZII3PCPgG7aTb5hW\/+bHEOZV4X4xEmZZ4a6tzja60ytxqHGSlzhEqAgCje3rYtMN2HdjKOBx+miNqOOB52tOe0f9UNjO6dWY9lJ1JdO\/Tyi9VqnPSR2LF1ZUsUZw3wvKtZoLBprb52vVmP1JepLp75EY7W+iHyL80k6zVXg58hHNMnXkYNlg9oIUBDtotcHTrI7pPGYgPIUFeuubvDROensfNZWa7Vf3Dqrt6211diKdHat+lavVmM7p1Zj6SXqSxcnmpONlTQ2WmPt1B+01tq5rbVXq\/WaU6uxFY2lt6KxnbM627pz1kY6O193K1+sX2o1dn3SWHqJ+u7cKH3tpT1dkW6UPbVWe7h7qi+d5tKI7KMSXaf9ZKM2Oqex5qLi2kbnNNY6BAJVEaAg6pHWB08fTIn6PRU\/nhJQjuLEdTc6rznp3Fb9qFibLHqtkdg16rti9bYdNCcbO6\/+ILF2trW2Grt9jSVWZ1vpJBrbVn1XrF6tK1Gbm7v\/f6Gkl51aKxpL3LHb15wVV2\/7tpWN7Q9rZWs\/x+pH7eN0URuNZWdF46jEzelc6aO2duzOuX07r1Z6V6STSKfWyrCxtbOt7F2xerXSq3XF6tTGiWylV2slaSx9nLjrkuaHMbV70EJgVAIURKMSZD0EIOAdAT1c63CqrnPriLWqM2FaFWnOoSDiGhhGgHkIQAACEIBA8AQoiIJPMQFCAAIQgAAEIDCMwJgZZtGCeb2S1ffUkkHhrq+vGwQGXANcA1wDXANtvAYGPR9DmOMN0W4WVRRJdof7Gl38ly5dMouLiwgMuAa4Biq\/Bn7ns581fzo3Z762sFD52VXe9xa+tmDm\/nTOfPZ3Plt4nFXGEeJZr7\/+ev+lwL4HZCAKCqJeIoe9GeqZ9C+CP\/iDPzArKytmdXU1KDl\/\/rxC3Beb1X\/xjW+YL795xUt59StnYn2Py5GNJ8QcRuNtS6xtiVP5\/cIXvpD6Wpd9U8Xm9Kd+6qeCus\/G5cPG2oR7knzVM7B\/EQb6i4Kol1i9GVJRJFG\/p0r8mZ+fNwu9\/wstJFFMClitG5fG0r\/wyVfMS5\/+vJcy8\/IrctHIV9f3uL5sZKw2bj4knWJsQ6x741wI7rPpXpMvv\/yyUmrUuvrg+vML\/TiP\/M0jQedTeWvS9Wt97Scn0F8URLuJVSEk2R3SQAACEIAABCDQIgIURC1KdlKoL7zwgvnqV79q1CbZ+KAf1QfF14Y4xaktsbYlTuV0cnLSvPTSS0atxqGK4mtDnMpfm65fxeu7UBD5nqEK\/NOH8syZZ3+LU8FxtR3RljgFuC2xtiVO5dQWCurvkwMHjImKaeb\/BsbZC+mA2f9fT93InzZdv01IkEcFURNw4SMEIAABjwjYImhnx5io2DmP3B3FFVsG7Zj9\/9m5UfZnLQQoiLgGIAABCDSRgAoeWwTF+W\/nZBc33yCdCh5bBsW5bedkFzfvnQ6HvCRAQeRlWnAKAhCAwF4Cj775TbPR7Zonn\/nMswkVPM96g3+ntRu8S2Wzc4\/mTHeja5afLH94pgqeDwcDOmntBmzBVIsJUBC1OPmEDgEIlEKguk319meYVOdNqSfp7c8wKdUBNg+eAAVR8CkmQAhAIFgC7tsf9eMkkODdtz\/qx0kgoRJGTQQoiGoCz7ENJoDrEPCJgC2C3DdFPvlXoC+2CHLfFBW4PVu1nAAFUcsvAMKHAAQCIWALI7W2OAoktGgYtjBSa4ujqA1jCGQlQEG0nxgaCEAAAs0jYIsgtSqKJM2LIpXHtghSq6JIkmohRhAYQICCaAAcpiAAAQh4T0AFkEQFkBXvnc7noAogiQogK\/l2YtUzAvx2CVAQuTToQwACEPCUwMG33zbTS0um873vPfdQhZAdqR8ndr4h7drBNbM0vWQudy7v8ViFkFWoHyd2nhYCeQhQEOWhxhoIQAACPhCwb4QSWiO9D34W4IN9IzSoLeAYtmgxAQqiFief0CEAAQhAAAIQeEaAgugZB35DoIEEcBkCEQIBfGUWiShxyFdmiWiYyEmAgignOJZBAAIQ8IqAiiF9RRYVr5wsxhkVQ3FfnRWzO7u0lQAFkceZxzUIQAACEIAABKohQEFUDWdOgQAEIFAuAb0Z0luick\/xYne9HdJbIi+cwYkiCHixBwWRF2nACQhAAAIjErDFkFpXRtzWx+W2GFLrio++4lNzCFAQNSdXeAoBCLSYwKNvftNsdLvmyWc+E09Bb4jiJN66Wm2G0+YezZnuRtcsP1lOXKU3RHGSuIAJCKQgQEGUAhImEIAABCAAAQiETYCCKOz8Eh0EqiDAGRCAAAQaT4CCqPEpJAAIQAACEIAABEYlQEE0KsE2rCdGCEAAAhCAQOAEKIgCTzDhQQACgRNw\/0VZtB9Y6O6\/KIv2AwuVcGogoIKohmM5EgIQgAAERiagAijuX5ZZneZHPsSPDVQAxf3LMqvTvB+e4kVTCVAQNTVz+A0BCEAAAhkJYA6BZAIURMlsmIEABCDgDYGDb79tppeWTOd733vuk94E6S1Qkmj+uXUjemsH18zS9JK53Lm8x1+9CdJboCTR\/J4FDCCQkQAF0S6wEydOGMnukAYCEGgggVa6rKInSQIDoqInSQILlXBqIEBB1IOuQujmzZtGon5PxQ8EIAABCEAAAi0iQEHUomQ3P1QigAAE9hFI+rpM+n3GKCAAgSQCFERJZNBDAAIQ8J2Aip6kr8uk17zvMaT0L+lvh1x9yq0wg0AsAa8KolgPK1Dar8r0dZn6FRzJERCAAAQgkIGA\/nZI5mqTRPMIBPISoCDqkbOFkIoh9XuqxJ\/19XVj5fHjxyZksRB2nj41Tz0V62PIeSC25nzO7L2hjPbBgwdGsmfv27eN0VugBFnvze+x792\/fL+ednpvtiRxfj56\/CiUe24j4nCvHdOC\/1EQZUzyqVOnzOLiYl+Wl5fN7d4Np+mii\/7u3bv7YpFOeLa2ts3m5qaXsrW9JRfNnTt39vkfzUtSnFG7EMZtidWnON99913z1ltv9e8N9h5RZHvt2jXz3e9+13z961\/fc8aJT3zCJEnc+V\/+R\/\/EyFdfr\/Pv3\/l+v\/Db\/GBz6Gfa1xjS+uXT9Rvnc7fb\/fBa07Ovf7MN+BcFUcbkrqysmNXV1b6cPXvWzMzMNF6mp6fN0aNH98Vx5MiRPp1Dhw6ZqakpL2VyYrLvY5z\/0dwkxRm1C2Hcllh9ilNvb9577z3zxTe+YX7irV8xP1Gw\/O0f\/nvmb\/3gp83Jsz+fe+9Xv3LG3PyTP4r9vPty3X\/sYx8zExMT5qMf\/ei+e5IvPhblh0\/Xb1xMesbZ59358+dN6P+jIOpl2H5Vpq\/L1O+pEn\/m5+fNwsJCX2ZnZ42KhaaLip3JycnYWASiM94x4+PjXkqn05GLsb5H8zIozqht08dtidW3OHUxvvDJV8xMCfI\/L\/6q+e23r5kHf\/cf5t\/\/5VfkYqrPS12fgVc6r5jf+PPfML\/U+8\/6MHVoKpXPae3svnW3vl2\/UR6zvWecfd7p2de\/eAL+RUG0m1wVQpLdIQ0EBhFgDgKVE9Df1UQP\/dc\/OWuGSXRNE8f6I+oD5tl\/cf4\/mzlgZBc3jw4CaQhQEKWhhA0EIAABDwn80u\/8v75XapOkbxDALxU7Elv8uK30kgDCJIQaCVAQxcFHBwEIQKAhBFQINcTVQtxU4ROVQjZmk9YToCBq\/SUAAAhAAAIQaCsB4n5OgILoOQt6EIAABCAAAQi0lAAFUUsTT9gQgECzCeiPqYdHYPp\/dJ3GDhsItJ0ABVHbrwDihwAEGkHg5PUr5szKOXPs1lrfX\/3tkIoiSV8R+SW9RHaRKa+HawfXzNL0krncuey1nzgXHgEKovBySkQtIkCo7SagYkeiwicq0ktCIuT+yzLFFR1Lh0AgLwEKorzkWAcBCEDAEwIqtltTcgAAEABJREFUfKLiiWuFuaHix\/3XZXHjwg5jo1YSoCDyOu04BwEIQAACEIBAFQQoiKqgzBkQgAAEIDASAb0d0lshK3HjkQ5gcb0EPDidgsiDJOACBCAAAQgMJ6AiyIqsbV+txggERiFAQTQKPdZCAAIQgEAaAthAwHsCFETepwgHIQABCMQTcP9lWbxFmFp9bWYjc\/tWRwuBPAQoiPJQYw0EILCXAKPSCdw4fdFcu3TV3Ds+t+cs+6\/LQimO5h7Nme5G1yw\/Wd4TJwMIlE2AgqhswuwPAQhAoAICtjBSG0pxVAE2joDAhwQoiD5EQWcAAaYgAIEGEVBRZKVBbuMqBGolQEFUK34OhwAEIJCfgIqe\/KtZCQEIuASeFUSuhj4EIAABCEDAYwLuP7N3+x67jGsNIEBB1IAk4SIEIACBYQT0d0PWxu1bXQit\/kVZkqSNDzsIJBGgIEoigx4CEIAABLwhoEJIb4OSRPPeOIsjjSRAQdTItOE0BCAQTwAtBCAAgXwEKIjycWMVBCAAgUoJnLx+xZxZOWeO3Vqr9NyqD1s7uGaWppfM5c7lPUfrzZDeAiWJ5vcsYACBjAQoiDICw7xeApwOAQi0l4CKniRpLxUiL4oABVFRJNkHAhCAQI0E3H+C7\/ZrdImjIdAoAp4VRI1ih7MQgAAEaiegf1GWJLU7V6AD+qrM3U5jV9w5+hDIQ4CCKA811kAAAhDwgIAKIb0NShLNe+Bm4S6oEIp+dSZd4QeVuSF7e0eAgsi7lOAQBCAAAQhAAAJVE6Agqpo450EAAm0gUEmMejOkt0BJovlKHKnoEL0Fkug4t1Vfb4ykRyCQlwAFUY\/ciRMnjCs9FT8QgAAEGkFARU+SNCKAlE6q4ImKllqd+ggERiFAQdSjd\/PmTWOlN+QHAsMJYAEBCEAAAkERoCAKKp0EAwEIhErgxumL5tqlq+be8bkPQ9RXZR8Oeh2NXempGvcz92jOdDe6ZvnJcqzv+nrMTqgvsWNaCIxCgILIoaevzfSmyBjjaOlCAAIQ8J+ACqHoV2fS+e95eg9V\/OgrMrtCfYn0VkcLgbwEKIjykmMdBCAAAQhURkBFj4qfuAOl13zcHLphBJi3BCiILImU7fr6urHy+PFjM4rYfepu7969ayRRPyySnadPzVNPxfo4Sh6qWBtlW\/ZY+ZRkOacKDiGfYa\/Fsj4vOzs7+z6HOlNvgSS2r8+qxpLl\/3JzzxrZSJqYh2F+D5tvYsx1++zeP8Q3dKEg2s1w2q\/LTp06ZRYXF\/uyvLxsbt++nUveffdd89Zbb\/X3sfvV1Z48edK88cYbRq3rg2IVnq2tbbO5uemlbG1vyUVz586doXnQh1tFQt6c5V2nXJ\/9+rlKc61cxuXUzW+0\/9prrxn5mjfOOtbVldO4WHVt6WIs8\/Oyvb33s\/ivVv\/YREWfVatT35Usn5e4GKvQJeVUbAedP2x+0Nq65pJircuf6LndbvfD+5Z9HohzqEJBlDGzKysrZnV1tS9nz541MzMzueTBgwfmvffeMz\/6+iXz5Tev1Co\/\/rO\/bL74M79ovvTmyh4\/XvnST\/fpHDp0yExNTXkpkxOTfR+PHj06NA\/T09MmjV3enCatU65v\/skfmS++8Y09fMvMe1JOk8589Stn+tdjHXySuKXR15XTON+OHDnSvxbL\/Lxo78OHD+f+LGb5vMTFWIUuKafb97fNiU+ciP2cS6\/5Kvwr8oykWIs8Y5S99Iyzz7vz58\/3r++Qf1EQZczu\/Py8WVhY6Mvs7KzRDSqv6OgX5141L33687XKD3zqc+aFl3\/EvPipvb5oLB874x0zPj7upXQ6HbmYKg8q6iYnJ1PZ5s1p0jo5+cInXykhz5+P3fMHEnKadK3NvPyKXKyFTRKzNPo6cxrnnyB2Svq86Fq3Ev08\/vw\/ftlYnfoSO3ZbrZePcb77ohuU0x2zY6YO9f6Ps4hI74v\/WfwYFGuWfcqyne094+zzTs8+XTshCwXRbnZv3ry526OBAAQg4B+Bk9evmDMr58yxW2t7nNPfCulfl1ml+hLpra5J7drBNbM0vWQudy7vcfuAOdAfq\/iJiiYO7M6rj0AgDwEKojzUKlzDURCAAASSCKjoUfETNy+95uPmmqpT0ZMkTY0Jv\/0hQEHkTy7wBAIQgAAEBhCIvhlyxwOWMdUMArV7SUFUewpwAAIQgAAEhhFQ8TPIZtj8oLXMQUAEKIhEAYEABCDQQAKDvhbT12Wa9yasgh2JfnVW8PZs10ICFEQtTDohQwAC4RBQ0aPiJyrShxPl3khUDOmNkCvS7bViBIFsBCiIsvHCGgIQiCeAtgYCKoJ0rIqfqEhv59VHIACBwQQoiAbzYRYCEICA1wRU9CSJ147jHAQ8I0BB5FlCvHUHxyAAgVoJ3Dh90Vy7dNXcOz63x4\/omyF3vMewIYO5R3Omu9E1y0+WB3qsr8hckbEdq49AICsBCqKsxLCHAAQg4AkBFT+DXBk2P2itz3Pu3w7F9X32Hd\/8JWALIn89xDMIQAACEEhFIPrVWapFGEEAAn0CFER9DPyCAAQg0GwCKob0RsgV6ZodVRnesycE4glQEMVzQQsBCEAAAhCAQIsIUBC1KNmECoE2ECBGCEAAAnkIUBDlocYaCEAAAh4S0FdkrshFO1YfgQAEkglQECWzYcZLAjgFAQjEEXD\/diiuH7cGHQQg8JwABdFzFvQgAAEIeEvg5PUr5szKOXPs1pq3Phbh2NrBNbM0vWQudy4XsR17QCA1Ae8KotSeYwgBCEAAAhCAAAQKIkBBVBBItoEABCAAAQhkIICpZwQoiDxLCO5AAAIQgAAEIFA9AQqi6plzIgQg0AYCxAgBCDSKAAVRo9KFsxCAAAQgAAEIlEGAgqgMquzZBgLECAEIQAACARGgIAoomYQCAQhAAAIQgEA+AhRESdzQQwACEIAABCDQGgIURK1JNYFCAAJNJnDj9EVz7dJVc+\/4XJPDGOr73KM5093omuUny0NtMSiGALs8I0BB9IwDvyEAAQhAAAIQaDEBCqIWJ5\/QIQCBNhAgRghAIA0BCqI0lLCBAAQgAAEIQCBoAhREu+k9ceKEkewOaSDQGAI4CgEIQAACoxMIsiByCxu3n4RLNjdv3jQS9ZPs0EMAAhCAAAQgECaB4AoiFTQqbJQu21ercRqxa9PYVmPDKRCAAAQgAAEIlE0guIIoLzAVTZK861kHAQhAoEwCJ69fMWdWzpljt9bKPKb2vdcOrpml6SVzuXO5dl9woGICNR8XbEGk4ibL2x7ZSrSu5pxwPAQgAAEIQAACFRMIriCyRY1asVSBY\/sajyrr6+vGyuPHj01esX7sPH1qntYsOzs78T709PLTBx+TGMk\/Sd48VLFO\/kmq5JiY04RrTf5JquAR6hniJykrz6b3edwxO\/Gf1YS8Rj838k9SUw5S3S917Up89rEtvtlnnVpdN6FLcAWREuYWQG5fc6PKqVOnzOLiYl+Wl5fN7du3c8ndu3f7rmxtbZvNzc3aZXt7vx\/372975WMcp63trb6Pd+7cGZoHfajFPW\/O8q7TmXKy6lzH5TSOoXRZOOblUMa6unIaF0vZeX706JF58uSpyZJX5daVJuT5+3e+bx48eGA2P9gc+pmOy0OTdD5dv3Hcut1u\/1mnZ56efbqPhSxBFER6CzRMikriysqKWV1d7cvZs2fNzMxMLjly5EjfpUOHDpmpqanaRX4cPnx4jx+TE5Ne+RjHyfp49OjRoXmYnp42aezy5jRpXV25jstpHEPpsnBMinMm52dhlP3qymmcz2XneXz8oOl0xozyqpzlkSbk+WMf+5iZmJgwH\/3oR4d+puPy0CSdT9dvHDc94+zz7vz58yb0\/wVREOktkBUlzPZtK90gkZ0tqNQfZDs\/P28WFhb6Mjs727856QaVR3ROZ7xjxsfHa5VOp9O70T4T1xfpffHR9cvtWx\/T8NcDZHJycqScpTknzqZqjuJixeWV1JetfIzz3WddnTmN4yKGnZI+0wfGDhj9p1wl5XGYXmvlY5zvvuimDk2ZsbExM9YZq+WzWiUH367faOx6xtnnnZ59unZClrGQg8sSmwohSZY1LbMlXAhAAAIQgECwBCiIgk0tgUEAAhCAAAQgkJbA84Io7QrP7fSWx379ZVvpPHcb9yAAAQgMJHDj9EVz7dJVc+\/43EC7pk\/OPZoz3Y2uWX6y3PRQ8L9hBIIriMRfBZAr0iEQgAAEIAABEUAgEEcgyILIvhly27jg0UEAAhCAAAQgAAERCK4gUhHkvh2yfQWLQAACbSBAjBCAAASyEwiuIMqOgBUQgAAEIAABCLSdAAVR26+ABsaPyxCAAAQgAIGiCQRXEOkrMn1tVjQo9oMABCAAAQhAIFwCHhZEo8G2xZBaV0bbldUQgAAEIAABCIRMILiCSG+I4iTkJBIbBCAQPoGT16+YMyvnzLFba0EHu3ZwzSxNL5nLnctBx9kPjl9eEQiuIHLfCrl9r6jjDAQgAAEIQAACXhEIriCKvh0SbenUIhCAAAQqJMBREIBAgwgEVxBF2asY0puiqJ4xBCAAAQhAAAIQsASCL4hsoLQQKJwAG0IAAhCAQDAEKIiCSSWBQAACEIAABCCQl0BwBZG+HouKvjbLAYglEIAABCAAAQi0hEBwBZGKn6i0JJeECQEIQAACEMhBgCUiEFxBpKCib4ikQyAAAQhAAAIQgEASgeAKIhVD0TdE0iUBQA8BCECgCQRunL5orl26au4dn8vsbpMWzD2aM92Nrll+stwkt\/E1AALBFUQB5IQQIAABCEAAAhComAAFUcXAOQ4CxRNgRwhAAAIQGJUABdGoBFkPAQhAAAIQgEDjCQRXEOnvh\/Q3Q65I1+RM4TsEIAABCEAAAuUSCK4gEi4VQK5Ih0AAAhCAAAQg4DWBWp0LsiBy3w6pXythDocABCAAAQhAwHsCwRVEKoDct0PqS+d9JnAQAhCAwAACJ69fMWdWzpljt9YGWHk+lcK9tYNrZml6yVzuXE5hjQkEiiMQXEFUHBp2ggAEIAABCECgLQQoiNqSaeKEQPkEOAECEIBAYwkEWRDpKzJXlB07Vj8qds620XnGEIAABCAAAQiETSC4gkh\/MzRIktLprkmyab0eABCAAAQgAIFACQRXEClP9k2P20qPQAACEIAABCAAgTgCbkEUN984nYog922P7Q8LROskw+yYhwAEIAABCEAgPALBFUR5U2QLJ4qivARZBwEIQKApBPATAvsJBFcQqbDJWtRozX408Zr19XVj5fHjxyav2N13nj41T2uWnZ2deB96evnpg49JjOSfJG8eqlgn\/yRVckzMacK1Jv8k9tr2sa0iV6OcIX6SsvL8nTcumN+88O\/M3R\/8ZPznNSG37mdH\/klGibPstT+0\/UPm1\/7s18wvPPiF3PfXsn1sy\/7ufUDXTegSXEFkE6aiyBWrj2tlF6eP0506dcosLi72ZXl52dy+fTuX3Fa52Z0AABAASURBVL17t7\/91ta22dzcrF22t\/f7cf\/+tlc+xnHa2t7q+3jnzp2hedCHW9zz5izvOp0pJ6vOdVxO4xhKZzm617e9zn1pX3vtNfPuu+\/uyXNSTvPmapR1VeQ5S06V16jYPKf5vIzCYpS1PuV0lDjSrPU91m6323\/W6R6ge4PuYyFLcAWRihu98YlKUUlcWVkxq6urfTl79qyZmZnJJUeOHOm7dOjQITM1NVW7yI\/Dhw\/v8WNyYtIrH+M4WR+PHj06NA\/T09MmjV3enCatqyvXcTmNYyid5fijr18yX37zinfyypd+2rz33nv78ldXTuNyXUWes+RUeY2KzXMdn4M4ZnE6n3Ia51+ROt9j1TPOPu\/Onz\/ffx6E\/Cu4gihPslQ8qZCSqD9oj\/n5ebOwsNCX2dlZoxtUXtE5nfGOGR8fr1U6nY6x4voinS8+un6Njz\/nZX1MkwM9HCYnJ0fKWZpz4myq5iguVpLYuXrZyscX5141L336897Ji596Ve7ty12dOa06z8qRFTd3WfpaL5Bxvvui8y2nZXLxPVY94+zzTs8+XTshy1howamgUWGTNS6tk2Rdhz0EIAABCEAAAs0n4GVBNApWWwypdWWUPVkLAQhAAAIQgEDYBIIriPSWJ07CTiPRQQACEIBAAwngskcEgiuIxNZ9M6S+dAgEIAABCEAAAhBIIhBcQaQCKPqGSLokAOghAAEIlEagwI1PXr9izqycM8durRW4q39brR1cM0vTS+Zy57J\/zuFR0ASCK4iCzhbBQQACEIAABCBQCgEKolKwsmlLCBAmBCAAAQgEQoCCKJBEEgYEIAABCEAAAvkJBFcQ6e+H9DdDrkiXCxGLIAABCEAAAhBoBYHgCiJlTQWQK9IhEIAABCAAAQjEE0BrTJAFkd4O2eS6faujhQAEIAABCEAAAi6B4AoiFUB6O2SDVF86O6aFAAQg0D4CRAwBCAwjEFxBNCxg5iEAAQhAAAIQgECUAAVRlAhjCDSQAC6HT+DG6Yvm2qWr5t7xuaCDnXs0Z7obXbP8ZDnoOAnOPwIURP7lBI8gAAEIQAACEKiYQHAFkf2bIf3dkBXpKuZa8HFsBwEIQAACEIBAmQSCK4gESwWQK9IhEIAABCAAAQh4TqBG94IsiGrkydEQgAAEIAABCDSQAAVRA5OGyxCAAAQaSgC3IeAtAQoib1ODYxCAAAQgAAEIVEWAgqgq0pwDgTYQIMbSCJy8fsWcWTlnjt1aK+0MHzZeO7hmlqaXzOXOZR\/cwYcWEQiiINK\/JrM5c\/tWRwsBCEAAAhCAAAQGEQiiINK\/KFMhJFGwaqMiPTIyATaAAAQgAAEIBEkgiIJImVFRJHH7GluRHoEABCAAAQhAAAJxBPYWRHEWDdOpAGqYy7gLAQhAAAIQgEDNBIIriMSTr8tEAYEABCAAgSQC6CEQJRBcQaRiSG+JXJEuGjhjCEAAAhCAAAQgYAkEVxDZwGghAIE2EyB2CEAAAtkIUBBl44U1BCAAgVoI3Dh90Vy7dNXcOz5Xy\/lVHTr3aM50N7pm+clyVUdyDgT6BCiI+hj41TQC+AsBCEAAAhAokkBwBZH+dkh\/M+SKdGmgaU0aO2wgAAEIQAACEAiLgKcF0WiQVQC5kmY3iqE0lLCBAAQgAAEIhEkgyIIozFQRFQQgAAEIBEeAgLwhQEHkTSpwBAIQgAAEIACBughQEPXI6+syfcXW6w79WV9fN1YeP35s8oo9aOfpU\/O0ZtnZ2Yn3oaeXnz74mMRI\/klsTga1d+\/eNZJBNmXMyT9JlRwTc5p0rfme613\/ovlRPiVRfR1j5VgSyXP8ZyspDwP0mXMas5f8k9TBJ+2Zymfe+yrr8j+T4ti5OdN1E7pQEGXM8KlTp8zi4mJflpeXze3bt3OJPvQ6emtr22xubtYu29v7\/bh\/f1suGl98jOO0tb3V99HNi81PtD158qR54403jNroXJlj+SYnq+YYl9M4htL5nmvrn1i6uVIu68ip64Pty7ey85wlp8prVLJ8XmxcVbfK6fnz5813v\/vdXPfWvPfkOtap4NCzoI6z05zZ7Xb7zzpdA\/b61jUeqgRXEOltT55k2XW2TdpjZWXFrK6u9uXs2bNmZmYmlxw5cqR\/xKFDh8zU1FTtIj8OHz68x4\/JiUmvfIzjZH384hvfMD\/x1q8MlC+\/ecX8\/aV\/Y75y7t8OtBu2z575IWfK9tWvnKmFY1xO4xhKZzlqjcZR0bUhieqrGlv\/onmuK6fKa1TKzvNP\/uf\/YP7pv\/+XZvbPb+\/5nGbJQRLHaCx1jn\/4n58yv3fx98xv\/53fznVvzXtPrmPd9PS0OXr0qLdx6hlnn3cqUvs3soB\/BVcQ5cmVvi6TaK1t1Y+T+fl5s7Cw0JfZ2VmjB0he0f6d8Y4ZHx+vVTqdjrHi+iKdLz66frl96+MLn3zFzKSQY5\/4rJl5+UdMGtvCbF5+RRhNp8JcdxJy6rJz+7KXk0k+al7irqmyr7PlX1yea8lp3LVWcp4PjB0w+k8s8rLX2iSOhV3vcWyy6HqfT\/k41hkb6f6a975c5ToVs5OTk97GOdt7xtnnnZ59ykvIMhZacCpohr3lyRAzpgER0N9gBBQOofQIkNMehMB+njx5ElhEhNMUAsEVRLYYUutKmoSomEpjhw0EIAABCEAgLAJEE1xBpKImTkg1BCAAAQhAAAIQSCIQXEGkQO2bIdtXi0AAAhBoMwFihwAEBhMIriBSMaQ3RDZs9aWzY1oIQAACEIAABCAQJRBcQRQNkDEE2kGAKCEAAQhAYBQCFESj0GMtBCAAAQhAAAJBEKAgakgacRMCEGg3gRunL5prl66ae8fnggYxsTZhppemzYX3LwQdJ8H5RyC4gsj9myH97ZBEOv\/Q4xEEIAABCEAAAhECtQ2DK4hEUgWQK9IhEIAABCAAAQhAIIlAkAWR3gq5khQ8eghAAAIQqJgAx0HAUwLBFUQqhNy3Q+pL5yl\/3IIABCAAAQhAwAMCwRVEHjDFBQi0mQCxQwACEGgkAQqiRqYNpyEAAQhAAAIQKJJAEAWRvhKzIji2b1vpkIIIsA0EIFALgZPXr5gzK+fMsVtrtZxf1aEP5x6aje6Geefj71R1JOdAoE8giIJIfyc0TPrR8gsCEIAABCAAAQjEEIgWRDEmzVPZN0Nu27wo8BgCEIAABCAAgaoIBFcQqQiKe1tUFVDOgQAEIACBJhDARwjsJRBcQbQ3PEYQgAAEIAABCEBgOIHgCiK9HdJbouGhYwEBCIRMgNggAAEIZCEQXEFkg1dR5IrV00IAAhCAAAQgAIEogeAKIhVBeksUlWjgjJtOAP8hAAEIQAACxREIriAqDg07QQACEPCHwI3TF821S1fNveNz\/jhVgicTaxNmemnaXHj\/Qgm7syUEkgl4WxAluzx4Rm+G9JZosBWzEIAABCAAAQhA4DmB4AoiWwypdeV5yPQgAAEIQAAC3hDAEU8IBFcQ6Q1RnHjCGzcgAAEIQAACEPCQQHAFkftWyO17yB6XIACBNhAgRghAoBEEgiuIom+HlAXp1CIQgAAEIAABCEAgjkBwBVE0SBVDelMU1TOGQEEE2AYCEIAABAIgEHxBFECOCAECEIAABCAAgZIJUBDtAtZbJMnu8HlDDwIQgIAHBE5ev2LOrJwzx26teeBNeS48nHtoNrob5p2Pv1PeIewMgRgCwRVEKmqioq\/NYmL\/UCV72UjU\/3CCDgQgAAEIQKAlBNoeZnAFkYqaqLQ9ycQPAQhAAAIQgMBgAkEURHqrM0wGYVABNWieOQhAAALNJ0AEEIDAIAJBFEQqaJJEwWtO7SCxBdUw2\/X1dWPl8ePHJq9YX3aePjVPa5adnZ14H3p6+emDj4mMMviYGGfZ\/DP4mBhnRh8zx1qDj5liTfAvc5wZORbhY6Y9Bvhnegx2zE78Z3XAuj3n9\/bw\/TO9Iwd7kvfeyrr8z6UoO\/usU9tLSfA\/QRRESVlSkTOswLFrZSfRGquLa0+dOmUWFxf7sry8bG7fvp1L7t69299+a2vbbG5u1i7b2\/v9uH9\/2ysf4zhl9TEuzrh9i9Rl9THv2dF1WWKty8eoz0njQf5liTNp\/yL0g3wsYv9Hjx6ZJ0+emlHiLdvHIuK837sX6caztbmV696a955cxzoVGnoW1HF2mjO73W7\/Wadnnp59ykvIEmRBpKJGogInTfJkm8ZONisrK2Z1dbUvZ8+eNTMzM7nkyJEj2s4cOnTITE1N1S7y4\/Dhw3v8mJyY9MrHOE5ZfYyLM27fInVZfSzq7Cyx1uVj2lgH+ZclzrTn5bEb5GOe\/aJrxscPmk5nbKR7Rtk+Rn3OM56cfHbf+chHPpLr3pr3nlzHuunpaXP06FFv49Qzzj7vzp8\/b0L\/X1AFkQobiQohSRnJm5+fNwsLC32ZnZ3t35x0Q84j8q8z3jHj4+MppDybTqfTu9E+E9cX6X3x0fXL7WfxUbZW3D3K7uvMqjnqTCtp4pNt1T6m8cvaJPknvRVrW1crP8pkeGDsgNF\/OidvjFpbpo95\/XLXjY2NyUUz1hkb6f6a555c9RoVjCoAqz437Xl6xtnnnZ59\/cQE\/OvZlRdAgKMUQiqetF6ifgA4CAECEIAABCDQTAI1eR1EQaRCRvzUJonmB4kKIckgG+YgAAEI1EXgxumL5tqlq+be8bm6XKjk3Im1CTO9NG0uvH+hkvM4BAKWQBAFkQqZYWIDpoUABCAAgVoJcDgEvCQQREHkJVmcggAEIAABCECgMQQoiBqTKhyFQEMI4CYEIACBBhKgIGpg0nAZAhCAAAQgAIFiCVAQFcuzDbsRIwQgAAEIQCA4AhREwaWUgCAAAQhAAAIQyEpgf0GUdQfsIQABCECgdAInr18xZ1bOmWO31ko\/q84DHs49NBvdDfPOx9+p0w3ObiEBCqIWJp2QIQABCEDAGBhAwCVAQeTSoA8BCEAAAhCAQCsJUBC1Mu0EDYE2ECBGCEAAAukJUBClZ4UlBCAAAQhAAAKBEqAgCjSxbQiLGCEAAQhAAAJFEaAgKook+0AAAhCAAAQg0FgCHhdEjWWK4xCAAAQgAAEINIwABVHDEoa7EIBAOwncOH3RXLt01dw7Phc0gIm1CTO9NG0uvH8h6Dj3BMfACwIURF6kAScgAAEIQAACEKiTAAVRnfQ5GwIQaAMBYoQABBpAgIKoAUnCRQhAAAIQgAAEyiVAQVQuX3ZvAwFihAAEIACBxhOgIGp8CgkAAhCAAAQgAIFRCVAQDSeIBQQgAAEIQAACgROgIAo8wYQHAQhAAAIQSEeg3VYURO3OP9FDAAINIXDy+hVzZuWcOXZrrSEe53Pz4dxDs9HdMO98\/J18G7AKAjkJUBDlBMcyCEAAAk0jgL8QgEAyAQqiZDbMQAACEIAABCDQEgIURC1JNGG2gQAxQgACEIBAXgIURHnJsQ4CEIAABCAAgWAIUBA1KJW4CgEIQAACEIBAOQQoiHYEGbJDAAAQAElEQVS5njhxwkh2hzQQgAAEIAABCNRDoJZTKYh62FUI3bx500jU76n4gQAEIAABCECgRQQoiFqUbEKFAAQg4AUBnICAhwQoiHpJ0ZuhXsMPBCAAAW8J3Dh90Vy7dNXcOz7nrY9FODaxNmGml6bNhfcvFLEde0AgNQEKotSonhmur68bK48fPzZ55dluxuw8fWqe1iw7OzvxPvT08tMHHxMZZfAxMc6y+WfwMTHOjD5mjrVYH+Ovp4wx7GGR4F\/mOEfxYdjaBB\/3xDFsjwHzRcSqz7PE58\/0jtmRi7nvrXnvyazb\/zyzzzq1\/aQE\/ouCyEmw\/n5o2NuiU6dOmcXFxb4sLy+b27dv55K7d+\/2T97a2jabm5u1y\/b2fj\/u39\/2ysc4Tll9jIszbt8idVl9LOrsLLHW5WPaWAf5lyXOtOflsRvkY5794taMGuvW9pb\/n+nt+30f79y5k+vemveeXMc6FRp6FtRxdpozu91u\/1mnZ56eff3EBPyLgmg3uWmKIZmurKyY1dXVvpw9e9bMzMzkkiNHjmg7c+jQITM1NVW7yI\/Dhw\/v8WNyYjLeRw\/8tcyy+hgXp92rrDarj0X5kSXWunxMG+sg\/7LEmfa8PHaDfMyzX9yaUWOtwsc4v7PoJief3XeOHj2a696a955cx7rp6Wnjc5x6xtnn3fnz5\/vPg5B\/URD1spu2GOqZmvn5ebOwsNCX2dnZfkGjm1Qe0X6d8Y4ZHx+vVTqdjrHi+iKdLz66frn9LD7K1oq7R9l9nVk1R51pJU18sq3axzR+WZsk\/6S3Ym3rauVHmQy1v5W8MWp9mT7m9ctdNzY2JhdHurfmuR\/XsUaFogrAOs5Oc6aecfZ5p2dfPzEB\/3p25e0NsJUjFUVWWgmAoCEAAQhAAAItJkBB1Eu+\/m7IlZ6KHwhAAAIQCJ4AAULgOQEKoucs6EEAAhDwlsDJ61fMmZVz5titNW99LMKxh3MPzUZ3w7zz8XeK2I49IJCaAAVRalQYQgACTSOAvxCAAATSEqAgSksKOwhAAAIQgAAEgiVAQRRsatsQGDFCAAIQgAAEiiFAQVQMR3aBAAQgAAEIQKDBBLwuiBrMFdchAAEIQAACEGgQAQqiBiULVyEAAQhAIEgCBOUBAQoiD5KACxCAAAQgAAEI1EuAgqhe\/pwOAQi0gUABMd44fdFcu3TV3Ds+V8Bu\/m4xsTZhppemzYX3L\/jrJJ4FSYCCKMi0EhQEIAABCEAAAlkIUBBloYUtBOIJoIUABCAAgYYToCBqeAJxHwIQgAAEIACB0QlQEKVhiA0EIAABCEAAAkEToCAKOr0EBwEIQAACEEhPoM2WFERtzj6xQwACEIAABCDQJ0BB1MfALwhAAAJtIECMEIBAEgEKoiQy6CEAAQh4RODk9SvmzMo5c+zWmkdeFe\/Kw7mHZqO7Yd75+DvFb86OEBhAgIJoABymINA0AvgLAQhAAAL5CFAQ5ePGKghAAAIQgAAEAiJAQdSoZOIsBCAAAQhAAAJlEKAgKoMqe0IAAhCAAAQgkJ9ADSspiGqAzpEQgAAEIAABCPhFgILIr3zgDQQgAIE2ECBGCHhHgILIu5TgEAQgAAEIQAACVROgIKqaOOdBoA0EiBECEIBAwwhQEDUsYbgLAQi0k8CN0xfNtUtXzb3jc0EDmFibMNNL0+bC+xeCjpPg\/CNAQeRfTprgET5CAAIQgAAEgiJAQRRUOgkGAhCAAAQgAIE8BOILojw7BbDmxIkTAURBCBCAAAQgAAEIZCVAQbRLjGJoFwQNBCAAgRYRIFQIWAIURLskbt68udujgQAEIAABCECgbQQoiNqWceKFQKsIECwEIACBdAQoiNJx+tBqfX3dWHn8+LHJK3bDnadPzdOaZWdnJ96Hnl5++uBjIqMMPibGWTb\/DD4mxpnRx8yx1uBjplgT\/MscZ0aORfiYaY8B\/p38jyvmqyv\/zHz8\/\/6f+M\/rgLXWB32eJT5\/ph\/MPTQb3Q3zc\/d\/7sN7rb3nhtbevXvXSMqKK+\/zya5z\/TIt+B8FUcYknzp1yiwuLvZleXnZ3L59O5foQ6Cjt7a2zebmZu2yvb3fj\/v3t+Wi8cXHOE5ZfYyLM27fInVZfSzq7Cyx1uVj2lgH+ZclzrTn5bEb5GOe\/aJrHj16ZJ48eWpGiXdre8v\/z3TvXiQnf\/d3f7d\/n7X32xDbkydPmjfeeMOoLSO+1157zbz77ru5nlF6tnW73Q9zoGef8hKyUBBlzO7KyopZXV3ty9mzZ83MzEwuOXLkSP\/kQ4cOmampqdpFfhw+fHiPH5MTk175GMcpq49xccbtW6Quq49FnZ0l1rp8TBvrIP+yxJn2vDx2g3zMs190zfj4QdPpjBnFG51LOy7bx7R+DLKbnHx23znx+X9gvvzmFS\/llS\/9dP\/e+KOvXxrJvx\/\/2V82X\/yZXzRfenNlpH3iOMnH9957zxw9ejTXM0rPNj3j7PPu\/Pnz\/ZhD\/uV5QeQf+vn5ebOwsNCX2dnZ\/s1JN6g8oug64x0zPj5eq3Q6nd6N9pm4vkjvi4+uX24\/i4+yteLuUXZfZ1bNUWdaSROfbKv2MY1f1ibJP+mtWNu6WvlRJsMDYweM\/tM5eWPU2jJ9zOuXu25sbEwumkMf+RvmpU9\/3kt58VOv9n18ce7Vkfz7gU99zrzw8o+YF3v7FR2r9pSTeZ5Ndo2ecfZ5p2ef9gtZnl15IUdIbBCAAAQgAAHfCeBf7QQoiJwU8E\/vHRh0IQABCEAAAi0iQEHUomQTKgQgUBsBDs5I4EDvC8KMSzCHwEgEKIhGwsdiCEAAAhCAAARCIEBBFEIWiaF+AngAgZIJ3Dh90Vy7dNXcOz5X8kn1bj+xNmGml6bNj\/3h1+p1hNNbR4CCqHUpJ2AIQAACEIAABKIEKIiiROLHaCEAAQhAAAIQCJgABVHAySU0CEAAAhCAQDYC7bWmIGpv7okcAhCAAAQgAIFdAhREuyBoIAABCLSBADFCAALxBCiI4rmghQAEIAABCECgRQQoiFqUbEJtAwFihAAEIACBPAQoiPJQYw0EIACBigmcvH7FnFk5Z47dWqv45GqPezj30Gx0N8zvf+HXqz2Y01pPgIKoYZcA7kIAAhCAAAQgUDwBCqLimbIjBCAAAQhAAAKjEah8NQVR5cg5EAIQgAAEIAAB3whQEPmWEfyBAAQg0AYCxAgBzwhQEHmWENyBAAQgAAEIQKB6AhRE1TPnRAi0gQAxQgACEGgUAQqiRqULZyEAAQhAAAIQKIMABVEZVNuwJzFCAAIQgAAEAiJAQRRQMgkFAhAIl8CN0xfNtUtXzb3jc+EG2YtsYm3CTC9Nmx\/7w6\/1RvxAoDoCSQVRdR5wEgQgAAEIQAACEKiZAAVRzQngeAhAAAIQqJMAZ0PgGQEKomcc+A0BCEAAAhCAQIsJUBC1OPmEDoE2ECBGCEAAAmkIUBCloYQNBCAAAQhAAAJBE6AgCjq9bQiOGCEAAQhAAAKjE6AgGp0hO0AAAhAoncDJ61fMmZVz5tittdLPqvOAh3MPzUZ3w\/z+F369Tjc4u4UEvC+IWpgTQoYABCAAAQhAoGICFES7wE+cOGEku0MaCEAAAhCAQJUEOKtmAhREvQSoELp586aRqN9Tterng7\/cMP\/rO79lPvjLu0HH\/UFL4lQS2xJrW+JUTh8\/fGD+6v0\/M48fPdAQCYBAm67fJqSLgqgJWSrZxw96hdD\/vvFbJZ9S\/\/ZtiVOk2xJro+JUYkaQJ71C6K\/+4vsj7MBS3wi06fr1jX2cPxREcVTQQQACEIAABCDQKgIURBnTvb6+booQe+wHf3HX\/FXvDU2d0ul0+u5s\/v97e3zpK3u\/fPAxiU\/Pvf5PGh+T4kzaO6N+Dzt3bd\/B3q80PrrrRulnjbXnXv+nSh+zxNd3rvcr6l\/WOLOcmdW2517\/J+pj1n2S7MfGnt2uo5\/TJPs4fd\/B3q+yfIw7M6vO5lRvT7Kurcq+h7D\/MypHG+soOU2Kue9g71cRzyvt0dsq+J9nn7Dgwxw9wJdeesnMz8+bU6dOmcXFxZFF+8ir\/\/ar\/8L8p194vVaRD3G+JOnr9tc9P4uPWWzdM0bt13Fu1jOz2o\/KJOv6JP+S9Fn3L8K+bF\/+5H\/8V31MzY3f\/Gbu+0XZPhbJ8dYf\/\/fccRbhx6A9iuJY1D5xvtq99awp6pmlZ6Cehf0LMcBfFEQpk\/pSryBaWVkxq6urCAy4BrgGKr8GPvftb5vD3\/mOeftb36r87Crve996+1vmO4e\/Y779uW8HHWeVTIs6S8\/AlI\/MRppREGVImyrjhYUFg8CAa4BrgGuAayDUayApLj0DMzwyG2dKQdRLmf3n9von9+r3VPxAAAIQgAAEINAiAhREu8lWISTZHdJAAAIQCJQAYUEAAnEEKIjiqKCDAAQgAAEIQKBVBCiIWpXu5GD1daEk2SKcmdDjVHyuhJO5+EhsrPGzYWhtjLYNI6rkKIgzmQ0z5RGgICqPbWN21s1HXxdK1G+M4zkcDT0+i0S5tGJ1IbbKp41T\/RBjVEw2RrUahyzKo+KUqB9qrIpNMUrUDzXOJsVFQdSkbPV95RcEIBBHQA+WOD06CEAAAmkIUBCloRS4DQ+S8BKs\/4tTEl5k+yNSnJL9M+FpFCef1\/DySkQJBCpWUxBVDNzX43SjlYR8sw09PvfaUh4litnVh9hXnJI2xBpi\/qIx2Vwqn+pH5xlDoCwCFERlkW3YvrrxSHQTapjruBshoDxGVAwh4COBWJ90D9I1LFE\/1igApY0v5BibliYKoqZlrAR\/2\/SBtLHatgSctW8Zcmy1w63RAeVVD9EaXeDoggkon5KCt2W7nAQoiHKCY1nzCOjGI5HntlUfKYkA20IAAokEVOAmTjJRCwEKolqw+3WoigN9OCXq++Ud3mQloBwqlxL1s65vkr3iU5wS9ZvkO77GE1AelU+J+vFWzdcqNsUoUb\/5ETU\/Agqi5uewkAj0gZRk2Kyxpm2IUzFKGpukDI4rTkmGJY00bUOMNjGKVWLHobaKURJqfE2Li4KoaRnDXwhAAAIQgAAECieQXBAVfhQbQgACEIAABCAAAT8JUBD5mRe8ggAEIACBighwDAREgIJIFBAIQAACEIAABFpNgIKo1ekneAi0gQAxQgACEBhOgIJoOCMsIACBGAL658Ix6lpU8sVKLQ5UdKiNUa2OtK36CAQgMBoBCqLR+LHaAwK4UD0BPYh9++fC8kdSPY3qTlR8Enui+sqFHdNCAAL5CVAQ5WfHSghUSkAPPiv2YDu2rdWrtbpoqzkrds6Oy2h1Rhn7DtpTZ1qxdnZsW6tXa3XRVnNW7JwdJ7WyS5pL0g9bM2w+aV\/0EIBAegINKIjSB4MlBEImoLcBis+2ekiq74p0srHiztm+nZOt1alv9cNa2WrdMLs6561\/trU+a2xFOtdHq3dbOy9bq1ff6otsk\/ZN0tuz5dcwG2tLCwEIJBOgIEpmwwwEaBTdowAAA1tJREFUvCWgB6AehFEHpdNcVB8dy0a2Vq++dHYcUqu4FF80Juk0F9VHx7KRrdWrL50dR1vNR3WMIZCKAEa1EqAgqhU\/h0NgPwE9bF3ZbzFY4z6QR9ln8Cn5Zl1\/1Hd30VginW3VL1PKYGV9d1v1JYNikS9RG42lH7SOOQhAoBgCFETFcGQXCBRKQA9BK3oo5t3c7qF2lH0Gna994yS6RjbywxXpZKfW6m1f+irFnq9WPhRxtvbRfrtiNC5iX\/aAAASKJ0BBVDxTdoRArQTsQ1cPYdcRje2cqx+1r33jJMu+Wi\/fJOpH10rv6jS24uqz9rWH1kTP1NjOaT6vaJ+8a1kHAQhUS4CCqFrenBYyAWLLTUDFh4oHSXQTzbk6jWUncfUh9BWT4lMsajVWH4EABMonQEFUPmNOgEDhBPSg1AMzurF0mpNefbVWNLZzajWOm7O6pDa6Nskuq17+WHHX6jx3nLWv9do3uk46zUmvvlorGts5tRrHzVldna18k491+sDZEAiBAAVR+ixiCYHKCOghZ8U+7DSWA7aVXn1XpJONRP2kuei8bKUrU3SG64\/60tkz1beiOavP09r1ttW+6rsind1b\/aQ52bjz6ktXlmh\/+aK2rDPYFwIQ2E+Agmg\/EzQQqJ2AHoZWrDN2rDZO5+rj5q3ObbVG4urS9LVGD+20ttZO61xx9drPimzsXNrWrpW91lvRWGLHtpXOFatX6+ptX3qJHSe11sa2rl2cTvNRfdLYjVHrNI7aSo9AYDQC7VxNQdTOvBM1BEYmUPSDWPtZGeScbFQISNSXrVorGocqNka1itG26iMQgMBoBCiIRuPHaggUToCH3H6kUSYaS\/ZboklDABsIQGA\/AQqi\/UzQQAACEIAABCDQMgIURC1LOOG2gQAxQgACEIBAVgIURFmJYQ8BCEAAAhCAQHAEKIgamFJchgAEIAABCECgWAIURMXyZDcIQAACEIAABIohUOkuFESV4uYwCEAAAhCAAAR8JEBB5GNW8AkCEIBAGwgQIwQ8IkBB5FEycAUCEIAABCAAgXoIUBDVw51TIdAGAsQIAQhAoDEEKIgakyochQAEIAABCECgLAIURGWRbcO+xAgBCEAAAhAIhAAFUSCJJAwIQAACEIAABPIT+GsAAAD\/\/4eHM2UAAAAGSURBVAMA7oIumw6p0WsAAAAASUVORK5CYII=","height":420,"width":580}}
%---
%[output:3edf40c1]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  --- S07 | Section 5: Filter the highly active compounds (IC50 <= 100 nM)  [Stories L2] ---\n","truncated":false}}
%---
%[output:96b83195]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  Activity cutoff: IC50 <= 100 nM\n","truncated":false}}
%---
%[output:6e6dd154]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  Active compounds: 9 \/ 50\n","truncated":false}}
%---
%[output:8b31d21e]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  Top 5 EGFR inhibitors (by IC50):\n","truncated":false}}
%---
%[output:3aa052c8]
%   data: {"dataType":"text","outputData":{"text":"    MoleculeChEMBLID    Name    Value_nM    pIC50 \n    ________________    ____    ________    ______\n\n     \"CHEMBL304271\"      \"\"       0.45      9.3468\n     \"CHEMBL67057\"       \"\"        4.5      8.3468\n     \"CHEMBL136491\"      \"\"         14      7.8539\n     \"CHEMBL302552\"      \"\"         22      7.6576\n     \"CHEMBL69960\"       \"\"         40      7.3979\n\n","truncated":false}}
%---
%[output:35a2a091]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  --- S07 | Section 6: Save the actives to SDF  [Stories L2] ---\n","truncated":false}}
%---
%[output:89a160c1]
%   data: {"dataType":"text","outputData":{"text":"[09:43:35][INFO]  Converting 9 active compounds...\n","truncated":false}}
%---
%[output:57e9007f]
%   data: {"dataType":"text","outputData":{"text":"[09:43:36][INFO]  Converted: 9 \/ 9\n","truncated":false}}
%---
%[output:3d6b2d96]
%   data: {"dataType":"text","outputData":{"text":"[09:43:36][INFO]  writeSdf: wrote 9 molecules to 'result\\runs\\20261224_094336_s07_egfr\\egfr_actives.sdf'\n","truncated":false}}
%---
%[output:19742a29]
%   data: {"dataType":"text","outputData":{"text":"[09:43:36][INFO]  Saved 9 active compounds: result\\runs\\20261224_094336_s07_egfr\\egfr_actives.sdf\n","truncated":false}}
%---
%[output:712d47cd]
%   data: {"dataType":"text","outputData":{"text":"[09:43:36][INFO]  Metadata CSV saved: result\\runs\\20261224_094336_s07_egfr\\egfr_actives_metadata.csv\n","truncated":false}}
%---
%[output:31f25953]
%   data: {"dataType":"text","outputData":{"text":"[09:43:36][INFO]  --- S07 | Section 7: Similarity screening against erlotinib  [Stories L2] ---\n","truncated":false}}
%---
%[output:4d060767]
%   data: {"dataType":"text","outputData":{"text":"[09:43:36][INFO]  Running similarity screening against Erlotinib...\n","truncated":false}}
%---
%[output:44508c51]
%   data: {"dataType":"text","outputData":{"text":"[09:43:36][INFO]  Calculating ECFP4 fingerprints of 9 actives...\n","truncated":false}}
%---
%[output:05726a99]
%   data: {"dataType":"text","outputData":{"text":"\r[#---------]  11% (1\/9) Fingerprints\r[##--------]  22% (2\/9) Fingerprints\r[###-------]  33% (3\/9) Fingerprints\r[####------]  44% (4\/9) Fingerprints\r[######----]  56% (5\/9) Fingerprints\r[#######---]  67% (6\/9) Fingerprints\r[########--]  78% (7\/9) Fingerprints\r[#########-]  89% (8\/9) Fingerprints\r[##########] 100% (9\/9) Fingerprints\n","truncated":false}}
%---
%[output:2fdd0dc2]
%   data: {"dataType":"text","outputData":{"text":"[09:43:37][INFO]  Top 10 actives most similar to erlotinib (Tanimoto, ECFP4):\n","truncated":false}}
%---
%[output:3ca8e256]
%   data: {"dataType":"text","outputData":{"text":"    Rank       ChEMBLID       Name    IC50_nM    Tanimoto_Erlotinib\n    ____    ______________    ____    _______    __________________\n\n     1      \"CHEMBL136491\"     \"\"        14           0.37313      \n     2      \"CHEMBL133024\"     \"\"       100           0.36364      \n     3      \"CHEMBL137364\"     \"\"        64               0.3      \n     4      \"CHEMBL68920\"      \"\"        41           0.18605      \n     5      \"CHEMBL304271\"     \"\"      0.45           0.17143      \n     6      \"CHEMBL67057\"      \"\"       4.5           0.16514      \n     7      \"CHEMBL67057\"      \"\"       100           0.16514      \n     8      \"CHEMBL302552\"     \"\"        22           0.16505      \n     9      \"CHEMBL69960\"      \"\"        40           0.15842      \n\n","truncated":false}}
%---
%[output:18427993]
%   data: {"dataType":"text","outputData":{"text":"[09:43:37][INFO]  Tanimoto score statistics:\n","truncated":false}}
%---
%[output:038c592a]
%   data: {"dataType":"text","outputData":{"text":"[09:43:37][INFO]    Maximum : 0.373\n","truncated":false}}
%---
%[output:8f28c3cc]
%   data: {"dataType":"text","outputData":{"text":"[09:43:37][INFO]    Median  : 0.171\n","truncated":false}}
%---
%[output:0d640fd4]
%   data: {"dataType":"text","outputData":{"text":"[09:43:37][INFO]    Minimum : 0.158\n","truncated":false}}
%---
%[output:1f752b99]
%   data: {"dataType":"text","outputData":{"text":"[09:43:37][INFO]  Tanimoto > 0.4 to erlotinib: 0 \/ 9\n","truncated":false}}
%---
%[output:9505ab66]
%   data: {"dataType":"text","outputData":{"text":"[09:43:37][INFO]  Visualizing the top hit: CHEMBL136491 (IC50 = 14.0 nM, Tanimoto = 0.373)\n","truncated":false}}
%---
%[output:8ce26279]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAkQAAAGkCAYAAADQTDpFAAAQAElEQVR4AeydB4AV1dmG34sKqCigKPaGxoJdrAE1lhh7QcUuKrbfRElsmGKJPVGj\/jYUDWABsWA0GmvEij92IvaGDVQUEKwI\/vOem4G7yy7sLrdMeUi+OzNnZs75vuesd989tdVP\/IMABCAAAQhAAAI5J9BK\/IMABCAAAQhkngABQmDOBBBEc+bDXQhAAAIQgAAEckAAQZSDSiZECOSBADFCAAIQmBcCCKJ5oce7EIAABCAAAQhkggCCKBPVmIcgiBECEIAABCBQOQIIosqxJWcIQAACEIAABFJCIDGCKCW8cBMCEIAABCAAgQwSQBBlsFIJCQIQgAAEEksAxxJKAEGU0IrBLQhAAAIQgAAEqkcAQVQ91pQEAQjkgQAxQgACqSSAIEplteE0BCAAAQhAAALlJIAgKidN8soDAWKEAAQgAIEMEkAQZbBSCQkCEIAABCAAgeYRQBDV58U1BCAAAQhAAAK5I4Agyl2VEzAEIAABCEBAgkFdAgiiujy4ggAEIAABCEAghwQQRDms9CyHvMoqq6jUSmN1eul1fB6n+9iQ+Tmn+9iYxfd9bMji93wvPp\/TsaHnnFZq9d+f0z0\/G9\/3eWxxmo9xWv3jnO7Vf9bXfj42X9vi6\/jotNjitPrH+L6P8T2fN9f8bmPv+J6tsftO932bz1tic3t3bvfjMv1cYxY\/U\/dYnqu4zDnlFj8TH+Nn4+v6x8bux+kcIVALAgiiWlCnzIoQ8Jfuu+++q1JzWnMKK303Po\/fbyyv+unxe6XH+s\/EedY\/+jlbQ+ml+fm89DmfOy02X9fPo\/61n4mf99HXpc\/42laa1pRz5+Xn4qPz8HmpOc3PxFZ6Lz6P7\/nZOM3ncfrcjn7WNrfn5nTf77ek7Pp5Op\/6ab5uLN336lvsh4++52Nsvq6E2b+4DJ83VIbT42fio9P8bHxdenS6zc+Upvvcab6HQaAWBBBEtaBOmWUn4C9Sf6HWz9hpvlc\/PanX9tfWFP\/iZxxf\/XfqXzf0TPx+fPQ7fq702mnxdUuOzq+hPJzme3PL08\/42fg5nzvN1z42ZL5n87M2nzdkfrc59\/2s32kor7SmOZ6GzPE43TH73OZzp\/m8peb3nU9L3+c9CFSSAIKoknTJOxEEyvUF7Hz8hV4alK+dXppWifOmlGFfYquED+XOszSm2G8fm1qO32\/Imvp+OZ+L\/fYxttL87afTS9N87fTStHk5d36lFuflNJ\/7GJuvbS6\/IfO9pprfb+qzpc+19L3SPDiHQDkJIIjKSbOseZFZJQjEvxBKj6XllKb7vPReU8\/9Xn0r15d\/ab6leTrd17H5OvbX506Prxs7+rnG7lU63f7FVg0\/XIbLK2dccZ7O1+brcuY\/t7xcZqmVlu\/zxu7NLd+m3ncZsbms+u\/5XmPpvmdr6H79fLiGQKUIIIgqRZZ8E0PAX7SxM\/7CrW\/xPR\/ndM\/3m2L18\/B1qQ9NyaOxZ5xXbKV5Oq2hd\/xMY\/ec7vux+bqhPCqV5nKdd\/1yfR3f8\/3GzM80ZI09H6f7HZcRX5frWIk8m+ubY4ut9N3GfIufrX8sfbep5y4jNudX6feamj\/PpYBAQlxEECWkInAjHQT8hR9\/2fvo62p47rJaWo7fjc15+NxHm\/2Pzddpstjv+semxGAGsfl5n\/tYSbOfcTk++rqc5cV5Ol9bU\/L2cw1ZU96Nn3G58Xlzji19rzll8CwEmkMAQdQcWjybWAL+Um\/oC9ZpvpdYx8vgmONznA1l5Xul5md87WP9d3wd3\/P9cpjzc77183Ka7znd5z7G5uv4no++buhenNbco\/MsNb\/vax9LzWnlLrs0\/6SflzH+sBSG80t6zPiXbwIIonzXf6ai9xeuf4GVmtOaE2Tpu\/F5\/fedp+\/5WP+er32vvpU+W\/+er\/3enMzv+7lSc1r8js8buxc\/U\/\/Yknfq59HQtf1wenysX47TneZnbD53Wmy+dnpsvm7sXvxMOY8uK86v3GXH+fkYl1Guo\/O077GVI9\/SPH1emqfL8bXTfV5qTvO9OZmfKX3H506b0zvcg0AlCSCIKkmXvKtOwF+opVbqgNNLr+PzON3HhszPOd3H2Bq7dnpDVvrenO6XPhefx8f678Xp8bH0fpxW\/+hnStN8HVtpeum575dez3ZeL8HPxxbfiq\/jY5weH+N0H+O00qPTbaVpTT2f23v17zd0XT+tftkN3Y\/T4mP8ztyu4+fmdKyfR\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\/Lw0eXLR+\/aR995W6dZMWXVRaeWXpwQfrBnL00VKr6NvmyivrpnMFAQhAICkEoq+o4AofEIAABAKBCRMmaOTIkRo69OFgf\/yj1KuXtOGG0iKLSG7xsfg59FDJduGF0m23FUXS119Lyy0nffddyGrmx3zzSVddJZ19tvTFFzOTOYEABCCQGAIIosRUBY5AoDoEvovUypgxYyIRc1uwCyNFc3TUhLP99ttr6aWX1hJLLKEttthCv\/\/9r4Ode67CGKAXXyx2hXXsKG20UXFKvafVn3qqNGiQ9Nxz0ldfSR9+2PC0+k02kfbeW7r66urESSkQaJgAqRBomACCqGEupEIgMwSefPJJbbnllurRo4c6d+6sBRdcUGuvvXbUzbVvsH5Rn9e1116rhx9+WOPHj1f79u218cYbq3v3zYKdcYZ0883FQdHuLvvyy6L48UBp2wUXSIccUhRJbkGaE7jzz5dat57TE9yDAAQgUBsCCKLacKdUCECgQgTIFgIQgEBLCCCIWkKNdyCQIgJHHXWU3Epk++yzz9SmTRutssoq2mWXXYKdGvV59e\/fXw899JDeeecdTYyagUaNGqXBgwcGO\/PMYhdY1GikDh2aHvjvfifZdthh1jvubrv\/fumEE6Sffiraxx\/Pus8ZBCAAgVoRQBDVijzltpAArzWVwBtvvCHb66+\/HkTQbbfdpg8\/\/FAeQ2Thc88998h2QdTnZdG03XbbBaFUKBSaWsQcn9t8c8nWpUvdxzw4e511pP33L9qmmyrqqqv7DFcQgAAEqk0AQVRt4pQHgSoRuO6662T7KWqKOfjgg7X33ntrOU8Bq1L5cyrG44jGjy8KIbcQ9ewp\/fDDnN7gHgQgAIHKEkicIKpsuOQOgXwQ+CFSF4MHD466vAaHgI888shwrPWHu8s8KHv++aVbby2aNdrTT0snd9XObQAAEABJREFUn1xr7ygfAhDIMwEEUZ5rn9gzS+COO+7Q559\/HmzdddcNs8Yc7CmnnKJjjjlG7733ni+ratdfL+28s3TAAZJXtO7cWbLdfruiLj3p8sulgQOr6hKFQaCWBCg7YQQQRAmrENyBQDkIuKsszscCyOdff\/21PHja9s033zipqvbLX0qdOkkPPCCdfvqsoj2G6LLLitfHHquwCnbxik8IQAAC1SOAIKoea0qCQFUIeMD0iBEjtNBCCwXb36OXo5KHDBmir776St27d1fXrl2jlOr+f\/nlpaFDJXeXnXee5JYhm704+mipT5\/iCtceTzRhglNTbrgPAQikikCrVHmLsxCAAAQgAAEIQKACBBBEFYBKlrkgkNggveq0Z5a5ZcjWoUOH4GvcjVbLAda\/+IXk1ap\/+kk6\/PCivfpqcE9XXCF5e4+xY4vT8adPl2zFu3xCAAIQqCwBBFFl+ZI7BKpKwLPLBg4cGMq08LH5YvTo0fJiixZHnn7vtFrZSScpbBY7ZYpk22svafLk4sBqd6EtuaT08MPSGWcUrVZ+Ui4EIJAvAgiixuqbdAikkMBdd90lr0a9zjrraNNNNw3mMNxq5OMhhxwSxhX5vJbmGWdrry3Z3nhDOvRQya1G9ccZeazRffeNq6WrlA0BCOSEAIIoJxVNmPkgEHeLeeXpOOJvv\/1Wt9xyS7g83P1U4ay2HwsvLA0fXrQOHaR\/\/EO68MKiT+5Wu\/DC6ere\/cZg+++\/hrzadvEunxCAQLkJkF+RAIKoyIFPCKSewDvvSN98c0PUKnSKDjrooJnxDB06NOxPtvnmm2u99dabmV7rk1VXlWw33ii1ir6Jrr12mh555Kng1u9+N5+WWebeYJ4Zt8cee0TdalG\/WrjLBwQgAIHyE4i+hsqfKTlCAALVJzBggPT008trzTUvlMcKxR7ErUbxeKI4PSnHXXaR\/vrXcZFoW129eu2u999\/P7h2fdSvZls76lfznmyHRv1qHiwebvLRDAI8CgEINIUAgqgplHgGAgkn8OOP0uDiLh2Kd+l45ZVXZBs5cqTat28fiY1eiY2ib9\/OUfdYV33xxRdya5AXjlw46lezDY\/61izw\/hH1q10Y96slLJJp06YlzCPcgQAEmksAQdRcYjwPgYQRwB0IQAACEJh3AgiieWdIDhCoOYGo8USffKKou0zaYouiO9df31W2TTYZr+OPvz4Rs8uKns3+2apVqzDwe4011tDLL7+s0kHhq666qm688Ub5mT\/84Q\/617\/+NXsGFU6ZOHGinn\/+ed12221yK9XRRx+tZZddNtj888+v9ddfX17yoMJukD0EIFBBAgiiCsItT9bkAoG5E7juuuIz0e\/pcPLtt4q60ArBRo3qrD337BnSk\/yxyCKLyN1jPt5888268sorg9nnXXbZRX\/60580Y8aMMGD83XffdXLZ7Pvvv9eYMWPqCJ7tt99etmWWWUaLLbaYunXrpn333Vf9+vWTlzH4JFKgtunTp+vVV19NdJdk2UCREQQyTKBVhmMjNAjkgsAHHxQXMmzbVjr44GLIUUOGvvxSwbz68wYbFNOT\/rlG1ELkhSULhYJ++9vfBnv88ceD22eccUYk7PaMYvpSe+21lzzOyBZuzuXDrTcWUQ8\/\/LAuu+wyuYXHYsfWpUsXLbjggvLg7VLB42dt48aNU9sI7lprraV99tlHp556atgk9\/bbb5fNfrmVyGOchg0bJv5BAAItJFDj1xBENa4AiofAvBK49triFhfR7+qoJaOYW9xi5Kt4kLXP02AWOxZDHqhss0j5+OOPVSgUNGjQIFk0xd1qcdean4sFj1tv3Iqz6667yhYLHh8tgPr27RtaeCx2bH5vgQUW0CqrrKLtttsu6l48Pgiehx56SLZ33nkniC+3IFnwXHDBBaFLr2fPnrKdeeaZuuiii+QZcEcccUQYyC7+QQACqSOAIEpdleEwBIoEPLPMNnBg8ToWPq+\/Lj31lNSuXdF69SreT9PnX\/7yF\/3yl78M9umnn4aWGbfyuDvNosSzz9ytZnOX1kILLaRY8Lj1x+N8\/vnPf8pmweMWHAup3XbbTSeeeKKuueYaPfLII8E+iJrYvvvuO1n4WAC5BclCy+LIZqFUKBTmiO+EE05Q7969NXXq1NB6NWnSpDk+n9ObhA2BRBNAECW6enAOAo0TiH7fR7\/wpajxRKuvLnXvXny2f\/\/iNhhem9G2yCLF9DR9zjfffPJAatvyyy8fBlq\/+OKLIQRvS+KuK4\/rsblL68dIGS699NKhhcdixq04Fk42Lz3w9ddf67XXXpO7tdyaY9G0zTbbyOb8C4U5C55QcMmH8\/O6TjYLKd+6+uqrtdFGG+mtt96St0jxeCeb72EQgEDyCSCIkl9HeAiBBgm4W8zmm0cdpahLSfr+e+mmmxT+ucXIFi6q8VHmMpZccknZ7rzzzqjF6yl5b7a4iOeeey6MJfryyy91+eWXR3F\/Lw9wdgtP\/0gRepyPRZOta9eucgtR\/G45jqeffroGDBgQzF18FkgeZ3THHXeoU6dOuueee3TuuecGK0d55AEBCFSeAIKo8owpAQIQgAAEIACBhBNAECW8ghLkHq4kiMCHH0oPPFC01q1nzS67\/XZpwgSpWzdpww2LliC3W+SKp7t7nZ\/45aeeeioMXO7cubNsxxxzjFobQvxAFY5nnXWWPOvMNnr0aPXp0yeUuuKKK2rIkCFyl58HW9vuu+++cI8PCEAg2QQQRMmuH7yDQIMEZsyQDj20aIccIi2xRPGxuAstzV1lxUga\/4z3Zjv88MNl8wyxxp+uzJ127drJXXk2b4viDXT\/9re\/hcI8ENuCyeOHbN5o9+233w73+IAABJJLYJYgSq6PeAaB3BN48EHp7rtnYYgaInT88Qp2wAHF9HfekbxkT\/S7WvvvX0zL2ufkyZPD4omFQiGIIQuiWsW4+uqryzZo0CAVCgWdcsopGjFiRHDn97\/\/vfbee+9gXuU6HmcUbvIBAQgkkgCCKJHVglMQqEvgmmukPfeUnnlmVvr990u2G24opnXpIv3f\/0lXXSWlcWZZMYo5f3rWmRdjdCuMt\/SwzfmNyt\/dfffdw2KNnunWq1cvffTRR0Eg3RBVjM3dav\/5z3\/kGWmV94YSmkKAZyDQEAEEUUNUSINAAgn06CEdd5w0fXrjzm288azxRI0\/ld47119\/fXA+aeLCM8p23HFHffbZZ2GxRm8F4jWTbO5WW3TRRcPYoksvvTT4zwcEIJA8Agii5NUJHkGgQQLuGltoIenKKxu8nfnEZ6LmsZdeeilMa\/cCi40HXP07rVq10k033RRWux41alTUlRn1Z\/7XDXerDR48OLQanXzyyTO71f57mwMEIJAQAgiihFQEbkCgKQQ8bveMM4qLMTbl+Sw9UzqYuk2bNokLzYtEujXIq2Z7+5B4nSI76m41jzEq7VZzOgYBCCSHAIIoOXWBJ00kwGMQgAAEIACBchNAEJWbKPlBoIIEvL6QZ5CdckoFC0lg1lOmTJG34SgUCvIGqgl0Mbi03nrrhY1jffHrX\/9aNneh+fq8887Tr371qzDOyDPQPM7I5nsYBCBQewIJFES1h4IHEEgygXPPlR55RGHG2TMls86S7PO8+ubxOVOnTtUvfvEL\/exnP5vX7Cr6\/oEHHqjjjjsubCdiwWPx48HWHmd08803h3FG\/\/d\/\/6cTTjghWEWdIXMIQKDJBBBETUbFgxBIBoGOHaULL5Tuuku6665k+FRpLzwex2UkbXaZfWrIvEjjlltuKduHH36o\/fbbTx4\/VDrOyHuu2eLYGsqHtIwTILxEEUAQJao6cAYCDRNYeGGpdByxV6fefnvJ5nsNv5WN1GeffVYvvPCCFl98ce3pxZhSEJZXz3YXn23ZZZfVo48+qn79+gXP3a1mIRQuoo\/SbrXokv9DAAI1IoAgqhF4ioVAcwjceGNxm474nUJB8urVNi\/a+O670oAB8d1sHePZZb17945EYfJmlzVGu3PnzmGvtdtuuy3stXbxxRfr1ltvDY97Ow93q9lKu9XCTT4gAIGaEEAQ1QQ7hUKgfAQmTZI23VQ6+mgpS\/uIesyQzfuEmVYtt+lw+S21zTffXBZDft8Dwl955RWfyt1qth49eqi0Wy3c5AMCEKg6AQRR1ZFTYGYIJCSQDh2k3\/5WmjFDOvBA6e23E+LYPLrhAcg2zzDbaqut5C0w5jHLmr3ubrHDDjtMX3\/9tXbddVd98cUXcrearaFutZo5SsEQyDEBBFGOK5\/QIQABCEAAAhAoEkAQFTk09EkaBFJD4LTTpL33liZNkvbaS1FLRGpcb9RRjx2y+YG0zC6zr43ZVVddpY022kjvv\/++DjjgAE2fPj3YUkstpYbGGTWWD+kQgEBlCCCIKsOVXCFQVQIeZP33vyvqVpL+8x+pT5+qFl\/2wl5++WU9\/\/zzwTy7rGfPnmUvo9oZtm3bVnfccUfYi+3BBx\/U2WefHcx+lI4z8uDxu+66y8kYBKpEgGJMAEFkChgEMkCgXTvpzjul9u2loUMl73tmS2No13jq3H8dP\/jgg2Ux8d\/LVB9WXHHFqG6Gar755tOf\/\/znYMOHDw8xeZzR1ltvre+++06HHHKIJk+eHCzc5AMCEKg4AQRRxRFTAASqR2D11aVBgyS3GHl7D9uIEUrVPw88vuWWW2b63CftzV0zIymebLvttjNbhpzy1ltv+RDMG8D6xAymTZsmm6\/n1XgfAhCYO4FWc3+EJyAAgTQR2H13yWsA\/vijZOvVS\/roo\/REMGTIEH311Vfq3r17sK5du6bH+SZ66kUan376adliEeRXR4wY4YMcc6dOnUL3WkjgAwIQqDgBBFHFEVMABCpNYPb8zzlH2nHHon32meQhON9\/P\/tzSUwpHUidhcHUDTEuFArabLPNgsX3vbWHlxnw9RVXXOEDBgEIVJEAgqiKsCkKAtUi0Cr6L9urW9tWWkkaO\/YTnXHGxdUqfo7leA2eZ555JmzH4S05Sh8ePXq0Ro0apQ4dOsibotpK72f5\/N5779XHH3+s1aN+Ty\/WmOVYiQ0CSSQQfW0m0S18KiXAOQQgAAEIQAAClSWAIKosX3KHQM0ILL64ZBs+\/Ae1adNdF154kgZUYcMz7801ZsyYsLaO19e58MILdfTRR2v77bfXMsssE8bFeJr5OVG\/nq0U0LXXXhsuPctqoYUWki0k5OCjtKuwUCjkIGJChMBsBGqagCCqKX4Kh0DlCay\/fmudd97ZoaD\/+Z\/\/0VNPPRXOW\/rx7bffyl1bXlPHdsEFF8h7dG255ZbyIoNt27bV2muvrX333TeYBxBb6Dz88MMaN26c2rdvr27duulnP\/tZsNgP5xvPLkvrvmVxLM09fvTRR7r\/\/vvDJrAWg819n+chAIF5J4AgmneG5ACBxBM48MAD5XVuPI17n332CcKkMaf9zLvvvisLGJvFzAknnBBaeLp06aJ27dppvfXWm+2olmcAABAASURBVDnG57TTTtMNN9ygJ554Qp9++mn4pb7KKqtou+22C3b88cerf\/\/+euihh\/TOO+9o4sSJevbZZ2UhZdN\/\/3kTV99z65Hz\/29yLg5uufPK1V6AcokllshuzEQGgQQTQBAluHJwDQLlJHDJJZfIrThupbEosvCxlZbh2U0LLrigLHzcxWVzd9fll18eBJKF0vzzz6811lhDu+22W7ATTzxRXkjxkUce0QcffBAWFrTwsQCyXXbZZTrqqKOCOLJQKhTqdgd581YPrr744uKg76zOLCvlXHo+Y8YMDRw4MCTlLfYQNB8QSAgBBFFCKgI3IFBpAqU7q7vbrF+\/frKVltu5c+ewv9bSSy8dBIxbeSxm3JLjXdlfeeUVffPNN3rttdf0j3\/8I9hFF10Uxghts802Wn755VUo1BU8P\/zwgyyk3NpkcWSBZaFl0WVzF5r3+LJQc+vTJptsUupS5s\/vu+8+jR07NohQr1Sd+YAJEAIJJYAgSmjF4BYEKkHAgscDnVu3bi23GNkGDx48s6jdd99dHhT9ySefhC4ut\/C4u+vUU0+VW5W8YKC3nZj5QnTiVqY33nhD\/\/znP0Oexx57bBBT3qbC5jFFFj4WQX379pW74CyOLJJsvr\/uuuuGrripU6eGbSs8nijKOhf\/jwdTWygWCnXFZC4AECQEEkIAQZSQikiFGziZCQIeo2MhFAdzzDHH6MUXXwyXFkq2cFHyYYFkEWMx41YlD5i2OLJ5JtgaURfarrvuqvrdZ+5Ccxebu8ri1qZLL700iC13q9ksgl5++WXZVl111bA+kVulSorP5KlbxGxuITLzQw89NJNxEhQE0kIAQZSWmsJPCEAAAhCAAAQqRqBUEFWsEDKGAASSReC4446Tp7bb3D21xx57hPFAbgE6+eST5eu11lpLtjZt2mjZZZcNs8zcreN1hdzt9uqrr8r2008\/yS1AO+ywQ5jJ9r\/\/+7\/yFHK3\/ticv49x95tnrLm1yO\/YWnlZ7QhPhw4ddOedd2rhhRfWTTfdpKuuuipYdCuT\/3dXmc1bdpj3kksumck4CQoCaSGAIEpLTeEnBMpMwDPKbO728nYa\/qVsweNB0h4w7YHTNg+K7tixozzw+eCDD1Y8wPq5556TzRuxWvBYBFkMeXq\/xZHFjq3+mKM5hbHOOuvMXDzS441sns4\/p3fSeM8zy7xUgc3+M7vMFKpplAWB2QkgiGZnQgoEckHA0+ttHtD89ddfa6WVVgqtRueff75uv\/32MKbH43o8q+zLL78M4scDsOMB1hZINo8hKiew\/fbbT7\/73e\/kwdo2j1fyHl\/lLKPWeT3wwANhZplnl1k0brPNNrV2ifIhkHsCCKLc\/wgAIK8EPJjZ5tlhZuDNRa+\/\/nr169dPXiDQQslm0eT71TR3y3kKum38+PFhhptbqprqQ9Kfc1dZ7KNbh+JuwziNIwQgUH0CCKLqM6dECCSCgLfJsHlhxK222iqMF0qEY5ETnpl26623yrbccstp5MiROumkk6I76f+\/BZ5FqGO0Mbss\/XVKBNkggCDKRj3mLArCLQcBt1LYnJdbKXxMknmQse3uu++WW6k8Punvf\/97klxskS9uhXNXoNd8snkRzBZlxEsQgEBZCSCIyoqTzCCQDgIeG+QB0TbP7tprr70S6\/gGG2wQtgaxg96c9vnnn\/dpKs0z8mJRZxFqS2UgOA2BDBJIpCDKIGdCggAEIAABCEAgwQQQRAmuHFyDQKUIeDPWOO\/evXuHLqn4OonHQw45RG5N+e6778KA7wkTJiTRzbn69OCDD8pLFKy88sphXSdvZzLXl3ggywSILUEEEEQJqgxcgUA1CHiKvQdTx2X16dMnPk308corr9TPf\/7zMF3dU\/OnT58uW6KdrudcPGbriCOOkGeW2eo9wiUEIFAjAgiiGoGn2OoTmDx5clhLZ+DAgfK6LzvttJNso0ePrr4zNSxxyJAh8mKK3bt3l80LM9bQnSYXvcACC8grZHsQ8iOPPKI\/\/elPwZqcQS0eLCnz008\/lQeIe2bZYYcdVnKHUwhAIAkEEERJqAV8KAsBr1Pz7rvv6p577pHXsfGqyzZ3S3Tp0kVebXnjjTeWfxk9+uij+te\/\/hVss80208SJE8viQxoyiVsp3AVlS4PPsY8WQxZFFkdeMdvm6\/h+ko8eTO3ZZd4Ed5lllkmyq\/gGgVwSQBDlstrTGbQFj7eS8LYS3l7CYsfm1p7ll19e3nPLwme33XYLiwt6Xy6bd2m3UPKKyuuvv35Y5M\/r7viXqs17bf3mN79pCZTUvePWsFGjRskzy\/bee2\/Z0haEu80shDxjy+b92MaMGVPTMDy26ZVXXtHw4cN18cUXz+aL\/WSbjtmwkACBRBFAECWqOnDmk08+kQWMhYxXTLZ56wZ361jQeLNR77nlDUj9jM2tPR999JEsbrwNgjcOPeqoo3TppZcG86aiHsjqbqIXX3xRw4YN04gRI+Tp27ZFF11UN998s7yvV9Zr4M47P4iE46LynmTmaUtjzN7awwOtbV5t28sGuEu0UrG4ZceiuvRn0y09Novwdu3ayfuw2Q8vIPn555\/XccVdfG+99ZYs3H\/5y1\/WuccFBCCQDAIIojnVA\/cqQsC\/WNxV4\/E7Nv9SWWONNdS6dWstu+yyYfaNW37c7WVzl8irr76qQqGgVVddVTvuuKNOOOGEIGAsYrwvlPP0X+kWPhZA\/fv3D8\/4OQskC6X6A1j9C8zmMUWFQiHsn\/X4448rq\/+++Ua67LJdtPDCE3X00X9MfZieKWfzOkVvvvmmvOKzW2JaEpgHZ7\/33nvyLDAP3vbPjX82bauttposHC183P0a\/2x6tWmbf\/bmm28+rb766tpll13Cz9GMGTPquBF3U3oAu5+tc5MLCEAgEQQQRImoBpyAAAQgAAEI1I4AJUsIIn4Kqk5g55131oABA8KAZg9s9l\/Zb7zxhtwt4YHPHiPiLi+PE7G5i8srKrvLy90O9913ny6NusOOO+442dwF4XVd6rcANRaYW5KefPLJmbf33HPP8Fe9y3f33McffzzzXpZObr1VmjRJUUtGK3XtumTqQ\/N2HrY777xTiy++uDy27Pzzz280Lg+cdxfp4MGDFXfFur67desmd5u6FXGHHXbQr3\/9a11++eUzfz7ffvtt\/fjjj\/KAbrc2xj+b\/rm0eeyQlzJ4\/fXXw4B+jyHq3LnzTD+8ZpJ9c8tQ7969Z6ZzAgEIJIsAgihZ9ZF5b9y9YPHjQP3Lx+ZfaP\/5z3\/kwc1ffvmlLFbc5XXqqafKts8++2ijjTYqy+KB\/sXVo0cPWUS98MILstkXd805zVOjPdDYA7idniW77rpiNEceWTxm5XOllVaSlxKw4PBUfIvs+rFZlCy22GKy+HHXmuvbXbE2i6Rvov5Ei3H\/nHl8VSzELXgsxv1z4\/FtcXds\/HPpn02Pb\/NU+rhMC2t34d17772yedD3999\/H5Z4WGGFFeLHqnykOAhAYG4EEERzI8T9shK46aab5HEeFkL333+\/bG6hWXvttdW2bduyltVQZgsvvHAQVxZfLtfmAbD+ZerFCt3S9Mwzz4QWo4beT2vaa69JI0dK7dtL++6b1iga99tjeyyGPHbnwAMPlIV36dOdOnWKWsZWD+suHXbYYTrvvPPCmkYWRC+99JIseCzGLX7cglQqeCySPIaoND+3Nlm42zywP25xsuBya1M8nshjirwMhFuMqvHzXeoj5xCAQPMIIIiax4un54GAf1nFU489S2wespqnV71ruhck\/OCDD2Tbf\/\/9w4rH7na54447QkuUB9baV9s8FVall+dWzDXXFJ846CAp0oTFi4x9nn766fIsL4sVH93qY4vDdJfWE088IdfpaaedFpYccGvgeuutFwZNx8\/56G5Tz0S0eUD0KaecIotntwZZ2Li1yS2NtniQtcWVW5vcQmRh7RZHm3354osvdPvtt4cZjs4fgwAEkkcAQZS8OsmsR24NGjt2rDxW4xe\/+MXMOP0Lx3+Vu9VmZmIFTzw9310hHhNi85ToP\/6xOOvKM5bcXefiPT7J5lYDX6fVvv1WihrmgvtHHBEOmfwoFAoaOHCg1lxzTb388sth7zPPZmwoWIsmixebhYy70DyFP27hWW655eSfUZvHDP31r3\/VXXfdJc92dPdX3L3m1qPSLjb\/rHism1uoPPvRZpF9ySWXhJZRd595zFFDPpEGAQjUlgCCqLb8m1h6Nh6z8HEk\/iXlAdAeqGo744wz5HEdXiPI96thFkL+i93m6f7+hWiR5LL9C86\/BD342tazZ0+5W8330mi33SZ9+aW0ySbSBhukMYKm+7zIIovIY9J8dBeoza06rk93pW0SQbCYcQuPxY\/NA6vd5XXjjTeGtammTJmiJZZYIuyb5gH+pV1s9bvXLIAs5uMuNguk+t1r9t4Lfzofd825xWjSpElOxiAAgQQRQBAlqDKy7Mr48ePDAFMPPrX4caz+i9s2bty48Ff9Flts4eSqmcuzWQx5XJM33IxXPPb6Ru5Ws5V2q1XNuTIWlNXB1I0hWmONNXTMMcfMvO1WHYtxi6Nnn31WFiMdOnQIY8ksYDww2oLGLYMeNO2f1c8++ywM7vcYodIutoa612YWNJeTq666KpTpmZIW3e5Cts3lNW5DIF8EahgtgqiG8CkaAhCAAAQgAIFkEEAQJaMeMu\/F9ddfH9YZ2mOPPcJ6Lg7Yf7XbfF76F72vq2l9+\/YNXXalW0DE44zcjebutdJxRtX0bV7Kev11yfbUU1K7dlKvXvOSW7re\/ctf\/qITTzwxmMcUeX87b676VATDrT8eQ+TuLpvr2NPs3a3mdYY8I6wS0XowtscTecab194655xzZKtEWQnOE9cgkFgCCKLEVk12HHN3lH8ZOSKPH\/LR2yR4XyibF9c7yNOffKNGdvXVV2vDDTeU14\/x4Fr7bCFka2icUY3cbFax114r2X76STLeRRZp1uupf\/iiiy6SzV1mXhixd+\/echepxwfVKrgVV1xx5ppJZ511lmxeq6hW\/lAuBCAwiwCCaBYLzipEwPtDeY+xlVdeWf4L3MV4pWqPn7B5DIcHuTq9VmZR5r\/ePfX+7rvvDuvUxL74l2hD44zi+0k8WgQ9+KBks399+vizCkYRcyXg\/wb+\/Oc\/yz\/7Nv8x4NWw5\/oiD0AAAhUlgCCqKF4yN4G4W8yDluPZZQMHDvStYHGrUbio4Ufpisde08ZbhNjsUkPdak5PqhUK0osvFu3++6WNNkqqp\/n0y+sgeV0j26RJk8KaSF9\/\/WM+YRA1BBJCAEGUkIpIiRvNctPbYNjc4uLZZZ527Ay8cq+3QfBsIJunNjs9CeYVj70MQPyXu\/96d+uWfWuoW81da75Xa7v3XmmxxSSLn9iXL76QbPvvr6g1Qrr5ZulXv4rv1j363bfeqpvGVeUIFAoFebq+rVu3TbXggn9Snz7zV65AcoYABOZKAEE0V0Q80FKpRoMKAAAQAElEQVQCHjdk88q9u+66q5ZZZpmQVdxi5BV+bYVC1JwR7iTjw4s0eu0hD7y1ed0Yr3jcULeat4BIgtc\/\/FD04te\/lrwQo69mzCgKoYkTfSVNmyZ9803xvP7nlCnFZ+unc105Au3atZNt8OCRGjOmp4YOlf72t8qVR84QgMCcCdQVRHN+lrsQgAAEIAABCEAgkwQQRJms1toH5a4kL2hnszfxOKEPP\/xQHmTdpk0beeVgm+8nyQqFgtyy5enattGjR4dtIOxj\/XFG8Vgj36u1de0qrbuudO65tfaE8ptDYM01C7rxRin6sdMpp0gjRoh\/VSBAERCoTwBBVJ8I12Uh4HV7vCKvbfnll5c3uXTG7i6bPn16GETq6c82pyfNvPXD8OHDZVt00UXlVY4vu+yy4GbpOKN4rFE8zig8UKUPd5PZvC1HXORFF0n\/+7\/Sa6\/FKXWP48dL\/fvPbu5eq\/skV9UksPvuUr9+0o8\/KvpvQ3r\/\/WqWTlkQgIAJIIhMASs7AQufONM+ffpovvnmi77sfww7jTs9bjHyeVJt9dVXl23QoEHRX+8FnXTSSXrssceCu\/E4o3isUTzOKNws88cnn0gPP1xcU8i\/NPfdV3JrkHettx177KwCV1lF+t3vpOOOm5VWeubxRe+8I9W30meycZ6+KM45R9pxR4WB8HvtpTAWzPWVvkjwGALpJIAgSme9JdrrCRMmyAvhWQTZevfuHfz1AnQff\/xxEBlbbrllSEvDxx577KGTTz45CLpevXrpo48+CgLJ3Wq2+t1qTY3J3Yo2dyP++9\/\/1oAB30WiS3JrwZprSlGvYrBll5W23146+mjpwgslb9b66quS1xqy1R8ofeqpUtQzqdtvV7BSf1ZeWfrLX2a3VnwTlGKqybnrwDMBLWq9ZIK3Y7PVxBkKhUAOCfA1mMNKr3TIFgnff\/+9dt5552ArrLBCKDJuNXLrUKEwbzPLQoZV\/Dj\/\/PO1ww47yMsIeCFJx+duNVtD3Wqlrnmm2vPPPx8Jmdt05plnat+oiadbt25q3759MPPZdtttddFFr+vii6W771bYcsPdYbaOHYvrCB18sHTBBdKwYdJzz0lffVW0e+4pLU1q21ah2+zPf5Zsde9ylWQCrus775QWWkgaPLho112XHI\/98+dxatHfPHWc8nIPPXvWSeICAqkjgCBKXZUl32ELIntp4WPzuVtV7o++NVu3bi1vjeG0NJkXlPQ4Iq+2\/cwzz6hv374z3Xe3mlfeLhSK3WoeL7XxxhurQ4cOwbwKtwWQhdBZZ50VhJEF0pQpU2Tz3lk9evTQnntOU6S7QqvOyy8rTJF364\/HCFkA+RekW3\/22acokPxL0zbTkZITrze01VaSrSSZ0xQQWG+9Yvdo7Kq7P596Kr6q\/vHrr6WXXpKmT5f8s\/jee5J\/Dks98TPu2i1N4xwCaSOQUEGUNoz4GxN49NFH9dprr2m55ZbTjjvuGMz3LBg8mNpjbpI6kNp+zsksbG6L+qvaRk0w11xzjUaNGhXM77jVaJdddpFje+ihh6IWnOc0efLkYB2jP\/s32mgj+ZlTo98k\/fv31xNPPKFJkyYFGz9+vB5\/\/PFIDG0cBtb6L23\/Fb7ggpLN+c\/NNthAUbde3ac8uNoWFRd18Uk\/\/7lm+0UWv+FnlloqvuJYawIHHih5TSmb14\/abz9p6tTKeOX833131ji1E04odtF26SLZFl1U8s\/X2LHF8u3bv\/6l6Ge4aMVUPiGQfgIIovTXIRFAAAIQgEBaCeB3YgggiBJTFdlwJB4n5H3LPKDa5qnpAwcODAHGXWjhIoUfbum59tprNWTIEG2yySbB4jC++OILjRs3To595MiR8uBy25dRP8NzUZ\/XsGHDdMEFF+ioo45S9+7dw\/ghjyOK35+X40orSbvtVjcHLwxui4oLLUSrrSbtvHPdZ+Krww9X5E98xTEJBC65RLL98pdS1NOqdu1a5pWn8r\/9tuRWHa8c4VanHXaQPHjb5lZItwTFA\/cvv7zYWuRWI9sCC0hrraWotbNYvluMzjtP8uxGm1uYinf4hEC6CSCI0l1\/ifLegsADjD3eJt63zA56g9SxUXt7l+hbd+utt3ZSqu3ggw\/Wfu7DKInC3YRPP\/10JCray+sVbbbZZlp88cWDlTzGaf4ItDhiCxHbAw9IFqzu1jzzzNmze\/BB6frrJY8zuvrq4rILUe+tVl9dwTzOzGJ4p52kvn2lK6+U\/I7HAtkKBWlO9z2ObcyYYrdZXPqhh0odOkgdOiiItjidIwTSTABBlObaS5jvgwYN0nfffRfGDa244oozvYtbjdwyUihE374z72TnxGOKHI1X3l7YiwP5AoNAGQl4Laqzz559KQUPwP\/3v6XTT5f+538U9kPzZr9vvinZ3ILTsWNxDJlbC6NGypkzFaOGyzBb0c\/5He+l5jzcWrTSStJKK0leDqB+GP7P2MLK5vyihtH6j3ANgdQRQBClrsqS6\/D1\/jM1ci\/uFnP3kc0tRJ5d1rt37+huxv4fhWMReNNNN0VnkhehDCd8QKACBNww2bdvcbmF+tnvuqt\/\/hTWqvLU\/VdekWzR3yhhdtiTTxZXKD\/1VCmeqbjRRnUH7rt7zYt23n9\/cekGD8r\/zW8kz1rs06duiZ4NZ+vdW1FXcN17XEEgjQQQRGmstQT67FlSr776qpZaaint5Lb5yEfPLLP9GH3L7rHHHlpyySWj1Oz93zPPPE7IY4o28HSc7IVIRAkh0L27ZPvTn2Z3qG9fyWsWeT+0PfdUWM3cK5p7gc\/SpydOlCyOrr1WssWrn3frJnl80KqrKmrllY4\/vmhXXCG5227EiNJcZp2z1tUsFpylmwCCaM71x90mEoi7xdxCssACC8gDqW+44YZUbdXRxFBneyyOPW4Zm+0BEiBQRgLery7qndbzzytY\/aw\/\/bQ4HT76zy\/670867TSF\/dHcmuPxRIstJvXoobDyeenq587PrUleR3XbbSWvkm3zYqFe\/NODsnfcsSiWSstcZBFpyJBid53TnYePGATSRgBBlLYaS6C\/77\/\/voYOHSoPpvYMK7vo9YicbvNg6m222cbJmbLXX39dtiejP7fbtWsnb+uRqQAJJpEElltO+sMfJHdl2bx9ix2N\/jNU+\/aKWmkl74xzxBGSzWN87rhDGj1aYX+0qBG30fseQD12bHGWmQdo27w3ngdpe+D1L34h2VxeqVlgHXxwscXJg7k\/\/rj0LufpIICXCCJ+BiAAAQhAAAIQyD0BBFHufwTmHcBFURu+xwl5dtVKK60UMnSL0IgRIzQisr\/97W+h9SjcyNCH1yOyeYNWzy7zvmYZCo9QEkygb19pypSieRNfu+o1p9zC4xllHiztgdM2D6L2lP0nnlBYS8gzwh57TBowoGi+v9de0jrrKOyD57xaYt7aw11nH3wgefC3Z7fZWpIX70CgFgQQRLWgnrEyl19++RDR1KlT5T26fFEoFLTVVlsF29XTX5yYIfPmrp5ZZnNYjB8yBaxaBBZYQHJ3ls1T511u69bS558rzChz2rBhCtPr3WXm6fYejO1B0362EjbffNKtt0ru0ot6keWuNlslyiJPCFSCAIKoElRzlqf35\/LmpW4p2XvvveUFGrOO4I477oh++XwebL311pNXsK5tzJSedQJuwbHYiOO0wLF50PTaaxdTO3QoHmv16Ymkd9+tsAefZ6fZ\/v73WnlDuRBoHgEEUfN48XQjBLxZ6cYbbywPot5\/\/\/3ljVwbeTQTyfHMMgdzrPcv8AkGgQoS8MKLDTW2nntucSZZBYtuVtZeeeKaa2a94oUePYNtVgpnEEgmAQRRMutlNq+SntC2bVvdfvvtWmKJJfTQQw\/pzxlenOTNN9\/UY489Js8ss1kAJr1+8A8C1SRwyCHSkUcWzdPwe\/aUJkyopgeUBYHmE0AQNZ8ZbzRCYIUVVgjT7+eff36dffbZcreSrZHHU5vs1iF3D3o\/M9uilRyYkVpKOJ53At7Ww\/bzn0ueyu+B1h54nXcuxD9XAjV7AEFUM\/TZLNizy86N2vAtGA477DDZXnvttcwE+8MPP2jw4MEhHg+ktoULPiAAgToEPPDbdttt0tJLS488IjW0wnadl7iAQA0JIIhqCJ+iIQABCOSOAAFDIKEEEEQJrZg0u3XyySdr33331ZQpU4Ltueee+uqrr9Ic0kzf77zzTn322Wdad9115b3LbDNvcgIBCMxGwK1DbiVya5GXAPD5bA+RAIEEEEAQJaASsuZCoVDQ9ddfr65duwZ74403dOihh8rdaGmP1eOHHMPR3gTKJ1h9AlxDYDYCHkdkMeRtRg4\/XBozZrZHSIBAzQkgiGpeBdl0wLOvhg8fLlv79u111113yStapznad999V96jbcEFF9QBBxyQ5lDwHQJVJ+BFGj37bOpUyStjT55cXDm76o5QIAQaIYAgagQMyY0QaEbyaqutJtuNN94Ytu447bTT9MADDzQjh2Q9Gm\/T4Wn2HTp0SJZzeAOBFBDw+kQbbii9+aZkcWRzq1EKXMfFHBBAEOWgkmsdorfu+P3vfx8Wa3TLynvvvVdrl5pd\/rRp0+rMLmt2BrwAAQiEFay9vYf3W\/OK1rahQwEDgWQQqC+IkuEVXmSOwFlnnaWddtpJX375ZdRcvpe+\/fbbVMXoLr9x48ZpnXXW0WabbZYq33EWAkkisOqqUtRorD\/+UcF69aqNd9570fbiiy9q2LBh8nIhHuu4yy671MYhSq05AQRRzasgHw60atVK3gi1S5cueumll5S2QcnxYGrWHcrHzytRVpbAzjtLZ59dtGeflbbfXnrhhVllenyR02w\/\/DArvTlnXjPM5rF\/Dz\/8sC677LLwvbN9lKm\/h9q3by+Pb9ww6sPrFamyP0YKzWuM3XvvvWF2bHPK4tlsEEAQZaMeiQICEIAABCAAgXkggCCaB3i82jwCHTt2lNfxWXjhhaMm8xt1zTXXBGteLpV72n9NTpo0abYCPObpkUcekWeXHXTQQbPdJyGZBPAqHQS8x9kTTyhqvZHirT2mTZOiRp1gM2Y0HMePP0q2d98tPnvttVK\/ftKuu0pRQ7R22OEfwdwa5Fahvn37yhMj3FrkVqPWrVvL5m7wvfbaS6eeeqoGDBgQ9in03owNl0pqlgkgiLJcuwmMzQsaxt1Pxx9\/vGxPPvlk1Tz95JNPoi\/Zh8MXY7\/o29PmRSS9ZpKF2u88N7ieN\/Z3RvSt7Ocs6urd5hICEJhHAuuuK7VtK1199ewZff+99OCD0lVXSZGm0U47SautpugPlKJZ\/ES9YEFQXXih9M9\/ShZJ0ppRZmvqZz\/7mTwuyP9tXx0VYEE0duxYffPNN8FGjx4d9l284IILdMQRR2jLLbfUAl5FUvzLGwEEUd5qPAHxetr6CSecIM\/csu2zzz6yUGmea7M\/7YUfP\/zwQ\/373\/9W\/\/79ddJJJwXbfffdteaaa6pNmzZadtll5b8WPYbpPQLJZgAAEABJREFUwujb03bbbbfp1VdfDRl6kGU4iT5+jP78tA0aNCi6khg\/FDDwAYGyEygUpEsvlU4\/XRo3rm720X+G+tWvpOOOky67TPrXv6S331ZoHfI9r4S93XbSUUdJkabRsGHSc8\/5ubWjZ9eWF4a95557dPHFF+uYY47RtttuqxVWWEGFQiFY3dK4yjMBBFGea7+GsXuRxq222kq28ePHy6LIXVZzc2nixIl6\/vnnZRFz5pln6szI3HLTrVs3LbroouGLzl94\/uLzF6Dt7rvv1uuvvy7n7xaen\/\/859GX51HRl+cFwTzD5LnoG9Tbi\/g89sHv2SzWLKi22GKL+BZHCECgzAQ22kjq1Uuq30gb9bAr6tGK\/puV\/vpX6a67FP0BI7nlyBY1+uqhhxT9EaSo20vRd4nkvNziZCuzm2SXYQKJFUQZZk5oEYH5559ft956a7DllltOTz\/9tE455ZTozuz\/v+WWW2TB4xkhiy22WDi3CPJUfpvFkUWSW3c6d+4cmrzd9O0mcNsdd9whN4u7idzT\/t1F5xYkjxmwWYxtFH2DeoxQXLrF029+8xvZnHbwwQfz16RBYBCoIIHzzlPUwis9\/njdQm6\/vSh4okZfRQ2+UYuv1Lp10eo+yRUEWk4AQdRydrw5jwQsXmy3R9927s7ytNiBAwfOlquFjAWPW3DcwmPxYhFjMWOzuHniiSfkAdFubXrsscfC4Ejfs3nApAdOlgoeF+LWJpvz9nTbfv36hU1pLb4WWmih0I3n1iE\/awHmIwYBCFSOQMeOUtSTHVp6KldK4nLGoYQQQBAlpCLy7Mamm26qSy+9NCA49thj9ULpgiRRqgdEjhw5UhMmTAgLO7p7y11bbv2xHXXUUerevXtYUyR6fOb\/P\/vsM9ncIvT3v\/9dXi3bQmr99deXB1C7tclmAeQF2eLxRBZI06dPj\/4CLc5C+e1vfyvPVJmZMScQgEDFCBx6qLTsshXLnowh0CgBBFGjaLgBAQhAoAwEyAICEEgFAQRRKqop+056ELTH\/Xz33XdyF5dbg+Kol1pqqbBdxuKLLx4nhaO7yGxu0fE4IrfwePaYW4u8+aq742w9evTQ4YcfrvPPP1\/unnv55ZfDdFt3v9niLrgzzjhDbnlyC9SUKVP0\/fffB7vkkktCeXxAAALlJ7DCCtIee8zKt1CQrrxSYRB11Pir+eabdY8zCFSSAIKoknTJu1kErrjiCm288cYaO3asPDXfY4dsXkTN02ZjweNp8+7CspixucvLY3w8BsgLrz311FOaPHmyfM8WCx6PJyodb+QB1jYLIAshz1hzl5qfb9euXVN95zkIQGAeCHz9teSZYmPGzMqka9fiIOr+\/SWWBJrFhbPKEmhV2ezJHQJNJ+DVYd2C06lTJz366KNhnI\/H+lj87LbbbooFjxdWs0haZJFFZNtggw3kvYj+8Ic\/aNCgQSodb1QqeOY03qjpXvIkBCBQTgJXXy1FfwvpllvKmSt5QaD5BBBEc2PG\/aoS8IJpXkfIK8V6ar5tlVVW0XbbbRdWtXYLz0MPPaR33nkntAK5JciDsIcOHapzzjlHhxxySIPda+IfBCCQKAKTJkmTJinqxpbcTXbYYeIfBGpKAEFUU\/wUXp+A1\/9x65DHEnkqvc3ixyLI0\/I9o8ziyCKpUChEX6SF+llwDQEIpIDAjTdKtm++kbz1xqqrpsDpjLuY9\/AQRHn\/CUhY\/MOHDw9T5b3n2WabbRZaexLmIu5AAAJlIHDDDZLNWR15pD8xCNSWAIKotvwpvR4Bb6TqJM8W8xGDAATKRSA5+YwcKb30kvTSS1LnzgqrTyfHOzzJKwEEUV5rnrghAAEIQAACEJhJAEE0EwUntSbgmWMeP+QtNg444IBau5O68nEYAmkhcN11szzt3VtMrZ+Fg7MaEmhVw7IpGgJ1CHgNoRkzZmi\/\/faTF1asc5MLCEAgEwQmT5aGDZMKhaIdcYT4B4FEEEAQJaIamuJEtp+ZNm2aBg8eHII8khGWgQMfEMgigZtvlrwY4zbbSLbVVstilMSURgIIojTWWgZ9\/sc\/\/qFx48ZpnXXW0eabb57BCAkJAhAwgQED\/Cn57x5b8YpPCJQQqNEpgqhG4Cm2LoF4dhmtQ3W5cAWBLBEYNUp68UWpUydpjz2kPfbIUnTEknYCCKK012AG\/H\/vvffk7Tg8mPqggw7KQESEAAEINERg+PArtckm9+jww6erTRsFa+g50iBQCwIIolpQp8w6BAZEbegeTL3PPvuoY8eOde5xAQEIZIPA1KlTdeWVp2nUqN3Uu\/eb2QiKKDJFAEGUqeokGAgkgAAuQAACEEghAQRRCistKy7\/+NOPsr20xEtqs0gbMX4oKzVLHBCYncBNN92kKVOmaOutt9aaa645+wOkQKDGBBBENa6AFBZfNpfvmXyPbPdteZ82GLmBunfvXra8yQgCEEgWASZOJKs+8GZ2Agii2ZmQUiUC1024TjYX12uJXj5gEIBABgm8\/PLLeuGFF7T44otrr732ymCEhJQFArMLoixERQyJJ\/DhDx\/qwSkPBmtTaKODFmN2WeIrDQch0EICV199dXjz0EMPVdu2bcM5HxBIGgEEUdJqJCf+XPfFdZr+0\/Rge3fcW53m75STyAkTAvki4NllQ4YMCUEfkbB9OoJTfEDgvwQQRP8FwaF6BDyQ+oYJN8ws8MhOR8485wQCEMgWAYuhr776Sj169NBaa62VreCIJlMEEESZqs50BHPvV\/fq42kfa\/W2qwfbst2W6XAcL1NGAHeTQIDB1EmoBXxoCgEEUVMo8QwEIAABCEAAApkmgCDKdPUmM7h4ZtmRix8pW0GFFjnKSxCAQHIJjB49WrZnn31WHTp0UM+ePZPrLJ5BICKAIIog8P\/qEfho2ke6\/6v71brQWocsfkiw6pVOSRCAQLUI9O\/fXzaX59llCy20kE8xCCSWQIIFUWKZ4dg8EBgwYUCYWdazQ08tMf8SweYhO16FAAQSSsD7EsbWp0+fhHqJWxCYRQBBNIsFZxUmMEMzNPCLgaEUZpYFDHxAILMEzjnnHNnGjRuntddeO7NxliUwMkkEAQRRIqoh+05M+2ma7p18r8b+MFZd2nTR1otsnf2giRACEFCbNm2gAIFUEEAQpaKa0uHk9z99r6ETh+rMcWfq0s8u1fs\/vB\/M3u\/yzi564ZsXtGv7XXVsp2NViP7ndAwCOSBAiBCAQAoIIIhSUElpcPHzHz\/Xhq9tqIs+vUg\/Rf9747s3tMFrGwQb892YEIJbhu7ucrdO7HxiuOYDAhCAAAQgkBQCCKKk1AR+pJcAnkMAAhCAQOoJIIhSX4XJCOD0T05Xx\/k7auTqI3XW0mfp6hWu1otrvhisa9uuyXASLyAAAQhAAAKNEEAQNQKmJJnTJhB4bOpjOqbTMVqgsMDMp1dqvZJsMxM4gQAEIAABCCSUAIIooRWTNrc8ewzxk7Zaw18IQAACpQTyfY4gynf9ly369vO111fTvypbfmQEAQhAAAIQqCYBBFE1aWe4rDXbrqnHpz6e4QgJDQLpJ0AEEIBA4wQQRI2z4U4zCPRdsq+u+PwK3TrxVv3w0w\/ymkR3T75btuk\/TW9GTjwKAQhAAAIQqD4BBFH1mWeyRC+4OGDFATpn\/Dlq\/3J7rfjKirpuwnXBJk6fqMXmW0wLtlpQ\/KskAfKGAAQgAIGWEkAQtZQc70EAAhCAAAQgkBkCCKIUVWXSXd2v4376z5r\/0bfrf6vx64zXPV3uCdZp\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\/wMAAP\/\/bZTBUAAAAAZJREFUAwBGMss3v0H2+wAAAABJRU5ErkJggg==","height":420,"width":580}}
%---
%[output:6816e0f6]
%   data: {"dataType":"text","outputData":{"text":"[09:43:38][INFO]  --- S07 | Section 8: Summary and key points  [Stories L2] ---\n","truncated":false}}
%---
%[output:9cbc8b50]
%   data: {"dataType":"text","outputData":{"text":"[09:43:38][INFO]  S07 complete -- EGFR bioactivity analysis finished.\n","truncated":false}}
%---
%[output:0823825d]
%   data: {"dataType":"text","outputData":{"text":"[09:43:38][INFO]  Files saved in: result\\runs\\20261224_094336_s07_egfr\n","truncated":false}}
%---
