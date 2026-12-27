%[text] # S05: Identify an unknown substance -- a forensic chemistry task
%[text] EasyMolKit applied stories -- layer 2
%[text] Story: at 2 a.m. a detective calls the forensic laboratory with an urgent request. An unlabeled capsule was found at the scene of a suspected poisoning. The victim is stable, but what was taken cannot be determined.
%[text] The laboratory ran LC-MS/MS (liquid chromatography-tandem mass spectrometry) and reconstructed the molecular structure as a SMILES string. Your task: compare the fingerprint of the unknown with a forensic reference database of 55 compounds and determine what was in the capsule.
%[text] **In this lesson you will:**
%[text] 1. Calculate the fingerprint of the unknown (its identity stays sealed).
%[text] 2. Load the forensic reference database of 55 compounds.
%[text] 3. Calculate Morgan fingerprints of all reference compounds.
%[text] 4. Run a batch identification search and rank all candidates.
%[text] 5. Make a shortlist of suspects with property profiles.
%[text] 6. Reveal the identity and interpret the forensic finding.
%[text] 7. Cross-validate the result with MACCS keys. \
%[text] Learning goals
%[text] - Apply fingerprint similarity to "identification" rather than compound screening
%[text] - Distinguish T=1.0 (confirmed match) from T\<1.0 (structural analog)
%[text] - Reach a forensic conclusion by combining FP similarity and molecular properties
%[text] - Understand database coverage: what T\<1.0 for every hit means
%[text] - Cross-validate with two independent fingerprint types \
%[text] Prerequisites
%[text] - F03 (fingerprints) and F04 (similarity) completed
%[text] - Recommended: the similarity search of F04
%[text] - No extra toolbox (MATLAB only) \
%[text] **Estimated time:** 25 to 40 minutes
%[text] Data:
%[text] - `data/list/forensic_challenge.csv` -- forensic reference DB of 55 compounds
%[text] - columns: ID, Name, SMILES, is\_drug, ChEMBLID, Category, Source
%[text] - compounds: everyday chemicals, food additives, prescription drugs (ChEMBL CC-BY-SA 3.0 / PubChem CC0) \
%[text] Reference: Rogers D & Hahn M (2010) Extended-connectivity fingerprints. J Chem Inf Model 50:742-754. doi:10.1021/ci100050t
%[text] Daylight Chemical Information Systems (1992) SMARTS -- A Language for Describing Molecular Patterns. (MACCS keys definition)
%[text] Stein SE & Scott DR (1994) Optimization and testing of mass spectral library search algorithms for compound identification. J Am Soc Mass Spectrom 5:859-866. doi:10.1016/1044-0305(94)87009-8
%[text] Swamidass SJ & Baldi P (2007) Bounds and algorithms for fast exact searches of chemical fingerprints in linear and sublinear time. J Chem Inf Model 47:302-317. doi:10.1021/ci600358f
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
logSection("S05", "Section 0: Setup", "Stories L2"); %[output:8a5f618a]
emk.setup.initPython(); %[output:8f3e0d6b]
%[text] Warm up the Python/RDKit process before the main run
mol_warmup = emk.mol.fromSmiles("C");   % methane -- lightweight
clear mol_warmup;
logInfo("S05: setup complete"); %[output:46619b72]
%%
%[text] ## Section 1: The unknown compound
logSection("S05", "Section 1: The unknown compound", "Stories L2"); %[output:01e2ce7b]
%[text] **Concept:** the forensic identification workflow. Modern forensic chemistry uses LC-MS/MS to determine the molecular structure of an unknown substance. The workflow goes as follows:
%[text] 1. \[unknown sample\]
%[text] 2. \[LC-MS/MS\] --\> SMILES string (molecular structure)
%[text] 3. \[calculate fingerprint\]
%[text] 4. \[compare with reference DB\] --\> ranked candidate list \
%[text] How to read T:
%[text] - T = 1.0 --\> confirmed fingerprint match
%[text] - T \>= 0.85 --\> very close structural analog
%[text] - T \>= 0.65 --\> same ring system or scaffold family
%[text] - T \< 0.65 --\> no close match in the database \
%[text] (These lines are the same as in Section 4. They are guides within this lesson, summarized in a table in docs/cookbook.md)
%[text] The middle line is 0.65 because the goal is identification. In identification the real target is a confirmed match at T = 1.0, and 0.65 is the lower limit for stating "there is no close match in the DB". Reporting "a match" with a low line is more dangerous in forensics, so the line is placed in this direction. The same middle line is 0.70 in the clustering lesson A02 and 0.60 in the virtual screening lesson R01 (because R01 wants to avoid misses). The value changes with the use.
%[text] **Important caution:** T = 1.0 proves that the Morgan fingerprints match. This is very strong evidence, but on its own it is not a legally confirmed identification. A full forensic report also needs matching retention time, accurate mass and MS/MS fragmentation pattern. This lesson concentrates on the fingerprint step.
%[text] **Sealed evidence** (for internal use of the forensic laboratory only)
%[text] - **Evidence tag:** FC-2026-0004
%[text] - **Sample type:** white powder from a capsule (0.3 g)
%[text] - **Scene:** apartment kitchen, water in a glass
%[text] - **Chain of custody:** received by the laboratory at 02:14
%[text] - SMILES reconstructed from LC-MS/MS at 07:55
%[text] - **Note to learners:** the variable UNKNOWN\_SMILES below holds the structure from the mass spectrometer. For the real challenge, do not look up the SMILES before the analysis is done. See Section 6. \
UNKNOWN_SMILES = "CN(C)CCCN1c2ccccc2CCc2ccccc21";   % sealed
mol_unk = emk.mol.fromSmiles(UNKNOWN_SMILES);
%[text] Calculate the fingerprint -- the identity is still unknown
fp_unk = emk.fingerprint.morgan(mol_unk);
%[text] Basic property profile for the suspect report
PROP_NAMES = ["MolWt", "LogP", "TPSA", "NumHDonors", "NumHAcceptors", ...
              "NumRotatableBonds", "RingCount"];
desc_unk = emk.descriptor.calculate(mol_unk, PROP_NAMES);
logInfo("Unknown compound -- evidence FC-2026-0004"); %[output:098496a6]
logInfo("  Molecular weight : %.1f Da", desc_unk.MolWt); %[output:0c56d3b3]
logInfo("  LogP             : %.2f      (lipophilicity -- octanol/water)", desc_unk.LogP); %[output:804c507b]
logInfo("  TPSA             : %.1f A^2  (polar surface area)", desc_unk.TPSA); %[output:779eedde]
logInfo("  HBD              : %d        (hydrogen-bond donors)", desc_unk.NumHDonors); %[output:7e653911]
logInfo("  HBA              : %d        (hydrogen-bond acceptors)", desc_unk.NumHAcceptors); %[output:65a6017e]
logInfo("  Rotatable bonds  : %d", desc_unk.NumRotatableBonds); %[output:158b6936]
logInfo("  Rings            : %d", desc_unk.RingCount); %[output:6f76ee54]
nOnBits_unk = sum(emk.fingerprint.toArray(fp_unk));
logInfo("  ECFP4 ON bits    : %d / 2048 (density %.1f%%)", ... %[output:group:7afc77f5] %[output:2de547fe]
    nOnBits_unk, 100 * nOnBits_unk / 2048); %[output:group:7afc77f5] %[output:2de547fe]
%[text] Draw the structure -- the shape is visible but the name stays sealed
figure("Name", "Unknown compound -- FC-2026-0004", "Position", [100 100 440 380]); %[output:98a1b12f]
emk.viz.draw2d(mol_unk, Title="Unknown compound  [FC-2026-0004]"); %[output:98a1b12f]
%[text] **Form a hypothesis:** before searching the database, narrow down the identity from the properties alone.
%[text] - All four of the Lipinski Ro5 criteria (MW \<= 500, LogP \<= 5, HBD \<= 5, HBA \<= 10) PASS. It is a drug-like molecule.
%[text] - TPSA is very low (\< 20 A^2). TPSA \< 90 suggests intestinal absorption and TPSA \< 60 suggests penetration into the brain. Drugs for the central nervous system are deliberately designed with low TPSA to cross the blood-brain barrier.
%[text] - There are 3 rings and HBD is 0. A tricyclic structure without NH or OH is a feature common to tricyclic antidepressants, tricyclic antipsychotics and some antihistamines. From the drawing too, you can guess the compound class by looking at the benzene rings, the size of the central ring and the substituent on the nitrogen. Compare this hypothesis with the search results of Section 4. \
%%
%[text] ## Section 2: Load the forensic reference database
logSection("S05", "Section 2: Load the forensic reference database", "Stories L2"); %[output:7d307b14]
%[text] **Concept:** reference databases. A forensic reference database (reference library) holds known compounds with confirmed structures and analytical data. Real examples:
%[text] - NIST/EPA/NIH Mass Spectral Library -- about 350,000 entries
%[text] - Cayman Chemical -- about 10,000 synthetic drugs and new psychoactive substances
%[text] - DEA Orange Book -- controlled substances of Schedules I-V
%[text] - SWGDRUG reference materials -- standards of seized drugs \
%[text] The forensic\_challenge.csv used here is a selected mini database with three compound classes:
%[text] - **Prescription drugs:** is\_drug = 1 (ChEMBL, CC-BY-SA 3.0)
%[text] - **Everyday chemicals:** is\_drug = 0 (solvents, foods, flavors, vitamins)
%[text] - **Stimulants:** caffeine, nicotine, theobromine (PubChem CC0) \
%[text] **Database coverage is an important concept:**
%[text] - unknown is in the DB --\> T = 1.0 is possible
%[text] - unknown is not in the DB --\> best match T \< 1.0 (an analog)
%[text] - unknown is completely new --\> all T \<\< 0.4 (no close match) \
DB_FILE = "data/list/forensic_challenge.csv";
refDB   = readtable(DB_FILE, "TextType", "string");
%[text] is\_drug is stored as numeric 0/1; convert explicitly to be safe
if isnumeric(refDB.is_drug)
    refDB.is_drug = double(refDB.is_drug);
else
    refDB.is_drug = double(str2double(refDB.is_drug));
end
logInfo("Forensic reference database: %s", DB_FILE); %[output:23aad612]
logInfo("  Total entries      : %d", height(refDB)); %[output:9ebd5919]
logInfo("  Prescription drugs : %d", sum(refDB.is_drug == 1)); %[output:568894a2]
logInfo("  Everyday chemicals : %d", sum(refDB.is_drug == 0)); %[output:6f1f305d]
%[text] Unique categories
cats = unique(refDB.Category);
cats = cats(~ismissing(cats));       % step 1: remove missing values
cats = cats(cats ~= "");             % step 2: remove empty strings
logInfo("  Categories (%d): %s", numel(cats), strjoin(cats, " | ")); %[output:39a4cb8e]
%%
%[text] ## Section 3: Calculate Morgan fingerprints of the reference database
logSection("S05", "Section 3: Calculate Morgan fingerprints of the reference database", "Stories L2"); %[output:4ad7313b]
%[text] **Concept:** building a reference fingerprint library. For a similarity search, the fingerprints of all reference compounds are calculated in advance. This corresponds to building a searchable fingerprint index.
%[text] In large virtual screening (millions of compounds), the fingerprint library is built in advance and stored in binary form. Here there are only 55 compounds, so calculating on the spot takes a few seconds.
%[text] An invalid SMILES string can make fingerprint calculation fail. Validity is tracked and the numbers of valid and invalid entries are recorded as quality control.
logInfo("Calculating ECFP4 fingerprints of %d reference entries...", height(refDB)); %[output:5aa09743]
ref_fps   = cell(1, height(refDB));
ref_valid = true(1, height(refDB));
for i = 1:height(refDB) %[output:group:5bceb595]
    smi = refDB.SMILES(i);
    if ~emk.mol.isValid(smi)
        logWarn("  skipped row %d (%s): invalid SMILES", i, refDB.Name(i));
        ref_valid(i) = false;
        continue;
    end
    mol_i      = emk.mol.fromSmiles(smi);
    ref_fps{i} = emk.fingerprint.morgan(mol_i);
    logProgress(i, height(refDB), "FP"); %[output:67b419e9]
end %[output:group:5bceb595]
nRefValid = sum(ref_valid);
logInfo("Fingerprints ready: %d / %d entries", nRefValid, height(refDB)); %[output:9925eb46]
%[text] Extract only the valid entries for the search
ref_fps_valid   = ref_fps(ref_valid);
ref_names_valid = fillmissing(refDB.Name(ref_valid),     "constant", "");
ref_drug_valid  = refDB.is_drug(ref_valid);     % double 0/1
ref_cat_valid   = fillmissing(refDB.Category(ref_valid), "constant", "");
ref_smi_valid   = refDB.SMILES(ref_valid);
%%
%[text] ## Section 4: Run the identification search
logSection("S05", "Section 4: Run the identification search", "Stories L2"); %[output:2e8feb24]
%[text] **Concept:** identification vs screening. The question of virtual screening (F04): "find compounds similar to the query". The question of forensic identification: "is the unknown in the DB?"
%[text] The same Tanimoto search answers both -- only the interpretation differs:
%[text] **Screening interpretation:** T \> 0.4 = a useful hit (pharmacophore match)
%[text] **Identification interpretation** (guides of this lesson; table in docs/cookbook.md):
%[text] - T = 1.0 --\> confirmed fingerprint match (the same compound if the DB is clean)
%[text] - T \>= 0.85 --\> very close structural analog
%[text] - T \>= 0.65 --\> same ring system or scaffold family
%[text] - T \< 0.65 --\> no close match; the unknown may be outside the DB coverage \
%[text] `emk.similarity.rankBy` makes one batch RDKit call for all N compounds: one IPC round trip instead of N separate calls.
tic;
id_result = emk.similarity.rankBy(fp_unk, ref_fps_valid);
tElapsed  = toc;
logInfo("Identification search complete: %d candidates ranked in %.3f seconds", ... %[output:group:7e124107] %[output:6c8cc249]
    numel(id_result.Scores), tElapsed); %[output:group:7e124107] %[output:6c8cc249]
%[text] Show the top 10
TOP_N = 10;
logInfo("--- Top %d identification candidates ---", TOP_N); %[output:54ee5d66]
logInfo("%-5s  %-28s  %-14s  %9s  %s", ... %[output:group:0c6bc560] %[output:9081aefe]
    "Rank", "Name", "Category", "Tanimoto", "Assessment"); %[output:group:0c6bc560] %[output:9081aefe]
for k = 1:min(TOP_N, numel(id_result.Scores)) %[output:group:39026911]
    idx   = id_result.Indices(k);
    score = id_result.Scores(k);
    name  = ref_names_valid(idx);
    cat   = ref_cat_valid(idx);
    if score >= 1.0 - 1e-6
        flag = "*** CONFIRMED MATCH ***";
    elseif score >= 0.85
        flag = "Very close analog";
    elseif score >= 0.65
        flag = "Same scaffold family";
    elseif score >= 0.40
        flag = "Moderate similarity";
    else
        flag = "Low similarity";
    end
    logInfo("  %2d.  %-28s  %-14s  %9.4f  %s", k, name, cat, score, flag); %[output:77a8a1bc]
end %[output:group:39026911]
%[text] **How to read:** if the score of first place is T = 1.0 it is an exact match; if T \< 1.0 it is a structural analog.
%[text] A large score difference between first and second place (above 0.2 as a guide) strongly supports a single identification.
%[text] The distribution of all scores shows that most reference compounds have T \< 0.2, so the unknown is structurally distinctive. Second place and below are compounds structurally related to the unknown.
%%
%[text] ## Section 5: Make a shortlist of suspects
logSection("S05", "Section 5: Make a shortlist of suspects", "Stories L2"); %[output:2a3cabb9]
%[text] A forensic identification report lists the top candidates with Tanimoto scores and main properties, so that toxicologists can compare them with the clinical symptom profile.
SHORTLIST_N = 5;
sl_names  = strings(SHORTLIST_N, 1);
sl_scores = zeros(SHORTLIST_N, 1);
sl_cat    = strings(SHORTLIST_N, 1);
sl_drug   = zeros(SHORTLIST_N, 1);
sl_mw     = zeros(SHORTLIST_N, 1);
sl_logp   = zeros(SHORTLIST_N, 1);
sl_tpsa   = zeros(SHORTLIST_N, 1);
sl_hbd    = zeros(SHORTLIST_N, 1);
for k = 1:SHORTLIST_N
    if k > numel(id_result.Scores); break; end
    idx = id_result.Indices(k);
    sl_names(k)  = ref_names_valid(idx);
    sl_scores(k) = id_result.Scores(k);
    sl_cat(k)    = ref_cat_valid(idx);
    sl_drug(k)   = ref_drug_valid(idx);
    mol_k = emk.mol.fromSmiles(ref_smi_valid(idx));
    d_k   = emk.descriptor.calculate(mol_k, ["MolWt", "LogP", "TPSA", "NumHDonors"]);
    sl_mw(k)   = d_k.MolWt;
    sl_logp(k) = d_k.LogP;
    sl_tpsa(k) = d_k.TPSA;
    sl_hbd(k)  = d_k.NumHDonors;
end
sl_table = table(sl_names, sl_scores, sl_cat, logical(sl_drug), ...
    sl_mw, sl_logp, sl_tpsa, sl_hbd, ...
    'VariableNames', ["Name", "Tanimoto", "Category", "IsDrug", ...
                      "MW_Da", "LogP", "TPSA_A2", "HBD"]);
disp(sl_table); %[output:3007f423]
%[text] Compare the properties of the unknown and the top candidate
TOP_MW   = sl_mw(1);
TOP_LOGP = sl_logp(1);
TOP_TPSA = sl_tpsa(1);
logInfo("Property comparison: unknown vs top candidate"); %[output:006ec365]
logInfo("  %-10s  %8s  %8s  %8s", "Property", "Unknown", "Top hit", "Diff"); %[output:04c9aac3]
logInfo("  %-10s  %8.1f  %8.1f  %8.1f", "MW (Da)",   desc_unk.MolWt, TOP_MW,   abs(desc_unk.MolWt - TOP_MW)); %[output:0e15c7de]
logInfo("  %-10s  %8.2f  %8.2f  %8.2f", "LogP",      desc_unk.LogP,  TOP_LOGP, abs(desc_unk.LogP  - TOP_LOGP)); %[output:42d8f9f2]
logInfo("  %-10s  %8.1f  %8.1f  %8.1f", "TPSA (A^2)", desc_unk.TPSA, TOP_TPSA, abs(desc_unk.TPSA  - TOP_TPSA)); %[output:423505c7]
%[text] Statement of confidence
topScore = id_result.Scores(1);
if topScore >= 1.0 - 1e-6 %[output:group:596014f4]
    logInfo("Identification: confirmed fingerprint match (T = %.6f).", topScore); %[output:2a14146f]
    logInfo("  The differences in MW and LogP should both be about 0 (same compound)."); %[output:5579cf81]
elseif topScore >= 0.85
    logInfo("Identification: very close analog (T = %.4f).", topScore);
    logInfo("  Not an exact match; confirmation with additional analytical data is needed.");
else
    logInfo("Identification: no close match in the DB (T_max = %.4f).", topScore);
    logInfo("  The unknown may be outside the database coverage -- expand the library.");
end %[output:group:596014f4]
%[text] **How to read:** if the top candidate is a prescription drug (IsDrug = true), possession without a prescription may be significant. The status message below ("a prescription or controlled drug has been confirmed") appears whenever IsDrug in the DB is true. Whether the substance is a controlled drug (a narcotic or psychotropic, for example) depends on the country and the law, and this lesson does not decide it.
%[text] The Ro5 of the top candidate can be checked by calculating its properties (MolWt, LogP, HBD, HBA) with `emk.descriptor.calculate` and passing them to `emk.filter.lipinski`. The unknown is a drug-like molecule that passes the Ro5.
%%
%[text] ## Section 6: The reveal
logSection("S05", "Section 6: The reveal", "Stories L2"); %[output:1320730b]
%[text] The name of the top candidate in Section 4 already gives the answer.
%[text] The identity of evidence FC-2026-0004 is ...
REVEAL_IDX      = id_result.Indices(1);
COMPOUND_NAME   = ref_names_valid(REVEAL_IDX);
COMPOUND_SMILES = ref_smi_valid(REVEAL_IDX);
IS_DRUG         = ref_drug_valid(REVEAL_IDX) == 1;
logInfo("================================================="); %[output:047d6fe4]
logInfo("Forensic identification result -- FC-2026-0004"); %[output:4464470e]
logInfo("================================================="); %[output:544635fb]
logInfo("  Compound name         : %s", COMPOUND_NAME); %[output:77a01a26]
logInfo("  Tanimoto score        : %.6f", id_result.Scores(1)); %[output:185d4111]
logInfo("  SMILES (reference DB) : %s", COMPOUND_SMILES); %[output:3b6f315e]
logInfo("  Prescription drug     : %s", string(IS_DRUG)); %[output:940bf875]
logInfo("-------------------------------------------------"); %[output:2363cfb2]
if IS_DRUG %[output:group:991c16e3]
    logInfo("Status: a prescription or controlled drug has been confirmed."); %[output:7e978bcb]
    logInfo("  Possession without a valid prescription may be illegal."); %[output:6a323d9f]
end %[output:group:991c16e3]
%[text] Reveal the identity and visualize the confirmed compound
mol_reveal = emk.mol.fromSmiles(COMPOUND_SMILES);
figure("Name", "Forensic identification -- confirmed match", "Position", [100 100 440 380]); %[output:2d9d65d9]
emk.viz.draw2d(mol_reveal, Title=COMPOUND_NAME + "  (confirmed match)"); %[output:2d9d65d9]
%[text] **Background:** imipramine (the answer to FC-2026-0004). Imipramine is the prototype tricyclic antidepressant (TCA). Roland Kuhn discovered it while screening antipsychotic candidates derived from phenothiazines (Geigy, Switzerland, 1957).
%[text] **Mechanism of action:** it blocks the norepinephrine (NET) and serotonin (SERT) reuptake transporters and raises synaptic monoamine levels. It also blocks muscarinic, histamine and alpha-adrenergic receptors -- the cause of its anticholinergic side effects.
%[text] **Clinical uses:** major depression (the first approved class of antidepressants), panic disorder, childhood enuresis
%[text] **Forensic and toxicological significance:** TCAs have a very narrow therapeutic window: therapeutic blood level 150 - 300 ng/mL; toxic level \> 1000 ng/mL; lethal dose (approximate) 15-20 mg/kg in adults. Symptoms of overdose: ECG changes (QRS widening, QTc prolongation), seizures, altered consciousness, life-threatening cardiac arrhythmia. TCA overdose is a major cause of prescription-drug deaths and is often encountered in forensic toxicology.
%[text] **Structural note:** dibenz\[b,f\]azepine skeleton = two benzene rings fused to a central 7-membered ring containing nitrogen. The N,N-dimethylaminopropyl side chain is essential for antidepressant activity. Removing one methyl group gives desipramine (the active metabolite).
%[text] **Related drugs of the TCA class:**
%[text] - desipramine (the desmethyl metabolite of imipramine; not in the forensic DB)
%[text] - amitriptyline (carbon in the central ring, with an N,N-dimethylaminopropylidene side chain)
%[text] - nortriptyline (the desmethyl metabolite of amitriptyline -- also in the forensic DB!)
%[text] - clomipramine (3-chloro substituted) \
logInfo("Background (imipramine):"); %[output:1d805ac3]
logInfo("  Prototype TCA, discovered by Roland Kuhn (Geigy, 1957)."); %[output:2e541b76]
logInfo("  Mechanism: inhibits NE and 5-HT reuptake."); %[output:360dafe8]
logInfo("  Therapeutic range: 150-300 ng/mL; toxic > 1000 ng/mL."); %[output:8f16194a]
logInfo("  TCA overdose: QRS widening, seizures, cardiac arrhythmia."); %[output:8ea20f83]
logInfo("  Related TCA in the DB: NORTRIPTYLINE (FC032) -- a metabolite of amitriptyline."); %[output:2047abc9]
%[text] **Comparison with close TCAs:** the DB also holds NORTRIPTYLINE (FC032). Nortriptyline is a tricyclic antidepressant (TCA) but not a metabolite of imipramine (the metabolite of imipramine is desipramine).
%[text] The ECFP4 Tanimoto similarity between imipramine and nortriptyline is low, about 0.26.
%[text] Even imipramine vs desipramine stays at about 0.61. Even between compounds of close structure, T falls far from 1.0. T = 0.7 cannot be regarded as identical, so identification needs a match at T = 1.0 plus independent evidence such as retention time and accurate mass.
%[text] Imipramine vs caffeine, on the other hand, is about 0.10, the level of completely different structures.
%[text] Imipramine has two benzene rings fused to a 7-membered ring (a dibenzazepine skeleton).
%%
%[text] ## Section 7: Cross-validation with MACCS keys
logSection("S05", "Section 7: Cross-validation with MACCS keys", "Stories L2"); %[output:77be7700]
%[text] **Concept:** confirmation with two fingerprints. With only one kind of fingerprint, two different molecules may, rarely, be hashed to the same bit pattern (a fingerprint collision). Cross-validation with a second, independent fingerprint type removes this risk.
%[text] ECFP4 (Morgan, radius 2, 2048 bits): data-driven hashing. It captures the local environment of each atom up to a radius of 2 bonds and is sensitive to small structural changes.
%[text] **MACCS keys:** rule-based, 166 bits defined by experts. Each bit = presence of a particular structural feature. Bit 125: presence of an aromatic ring; bit 160: an amine (exocyclic N). Easy to interpret and not sensitive to minor substituent changes.
%[text] **Cross-validation protocol:**
%[text] - ECFP4 T = 1.0 and MACCS T = 1.0 --\> highest confidence
%[text] - ECFP4 T = 1.0 but MACCS T \< 1.0 --\> investigate further
%[text] - ECFP4 T \< 1.0 and MACCS T = 1.0 --\> a structural analog was found \
logInfo("Cross-validating the identification with MACCS keys..."); %[output:344e17da]
%[text] Calculate the MACCS fingerprints
fp_unk_maccs   = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol_unk);
fp_top_maccs   = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol_reveal);
%[text] Tanimoto scores from both fingerprint types
t_ecfp4 = double(py.rdkit.DataStructs.TanimotoSimilarity(fp_unk, emk.fingerprint.morgan(mol_reveal)));
t_maccs  = double(py.rdkit.DataStructs.TanimotoSimilarity(fp_unk_maccs, fp_top_maccs));
logInfo("Fingerprint cross-validation:"); %[output:0bf29936]
logInfo("  ECFP4 (Morgan r=2, 2048 bits): T = %.6f", t_ecfp4); %[output:4607b3b6]
logInfo("  MACCS (166 expert rules)     : T = %.6f", t_maccs); %[output:00ba5acc]
if t_ecfp4 >= 1.0 - 1e-6 && t_maccs >= 1.0 - 1e-6 %[output:group:6be0bc26]
    logInfo("Cross-validation: both ECFP4 and MACCS confirm identical fingerprints."); %[output:676ccdfd]
    logInfo("  Identification confidence: highest."); %[output:842d3ca0]
elseif t_ecfp4 >= 1.0 - 1e-6
    logInfo("Cross-validation: ECFP4 confirms; MACCS shows a minor difference.");
    logInfo("  A fingerprint collision is unlikely -- but check the MS/MS data.");
else
    logInfo("Cross-validation: the fingerprints differ. Reconsider the identification.");
end %[output:group:6be0bc26]
%[text] Run a MACCS-based identification search over the whole DB
logInfo("Running a MACCS identification search over %d compounds...", nRefValid); %[output:5424e634]
maccs_fps = cell(1, nRefValid);
for i = 1:nRefValid %[output:group:0b572869]
    mol_i      = emk.mol.fromSmiles(ref_smi_valid(i));
    maccs_fps{i} = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol_i);
    logProgress(i, nRefValid, "MACCS"); %[output:84f4b489]
end %[output:group:0b572869]
maccs_result = emk.similarity.rankBy(fp_unk_maccs, maccs_fps);
MACCS_TOP_IDX  = maccs_result.Indices(1);
MACCS_TOP_NAME = ref_names_valid(MACCS_TOP_IDX);
MACCS_TOP_T    = maccs_result.Scores(1);
logInfo("MACCS top hit: %s  (T = %.4f)", MACCS_TOP_NAME, MACCS_TOP_T); %[output:9eda134e]
%[text] Check for agreement
if strcmp(MACCS_TOP_NAME, COMPOUND_NAME) %[output:group:39450b0f]
    logInfo("Agreement: ECFP4 and MACCS identify the same compound."); %[output:616264f4]
    logInfo("  Final conclusion: %s -- confirmed.", COMPOUND_NAME); %[output:83798b19]
else
    logInfo("Disagreement: ECFP4 top=%s, MACCS top=%s.", COMPOUND_NAME, MACCS_TOP_NAME);
    logInfo("  Investigate in detail with additional analytical data.");
end %[output:group:39450b0f]
%[text] **Robustness of the search and limits of the DB:**
%[text] - Searching with AtomPair (pairs of atom types and their distance) instead of ECFP4 gives the same top compound. When the identification agrees across fingerprint types, confidence in the result grows.
%[text] - Querying a substance in the DB (for example FLUCONAZOLE) gives T = 1.0 in first place. Second place and below are compounds sharing substructures such as the triazole ring.
%[text] - If the unknown is not in the DB, the top score stays at T \< 1.0 and the top hit is a structural analog, not the same compound. This is the "database coverage gap", and forensic DBs need regular updates to keep up with new substances. \

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:8a5f618a]
%   data: {"dataType":"text","outputData":{"text":"[09:42:53][INFO]  --- S05 | Section 0: Setup  [Stories L2] ---\n","truncated":false}}
%---
%[output:8f3e0d6b]
%   data: {"dataType":"text","outputData":{"text":"[09:42:53][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:46619b72]
%   data: {"dataType":"text","outputData":{"text":"[09:42:53][INFO]  S05: setup complete\n","truncated":false}}
%---
%[output:01e2ce7b]
%   data: {"dataType":"text","outputData":{"text":"[09:42:53][INFO]  --- S05 | Section 1: The unknown compound  [Stories L2] ---\n","truncated":false}}
%---
%[output:098496a6]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]  Unknown compound -- evidence FC-2026-0004\n","truncated":false}}
%---
%[output:0c56d3b3]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    Molecular weight : 280.4 Da\n","truncated":false}}
%---
%[output:804c507b]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    LogP             : 3.88      (lipophilicity -- octanol\/water)\n","truncated":false}}
%---
%[output:779eedde]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    TPSA             : 6.5 A^2  (polar surface area)\n","truncated":false}}
%---
%[output:7e653911]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    HBD              : 0        (hydrogen-bond donors)\n","truncated":false}}
%---
%[output:65a6017e]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    HBA              : 2        (hydrogen-bond acceptors)\n","truncated":false}}
%---
%[output:158b6936]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    Rotatable bonds  : 4\n","truncated":false}}
%---
%[output:6f76ee54]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    Rings            : 3\n","truncated":false}}
%---
%[output:2de547fe]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    ECFP4 ON bits    : 29 \/ 2048 (density 1.4%)\n","truncated":false}}
%---
%[output:98a1b12f]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAbgAAAF8CAYAAAC9s64RAAAQAElEQVR4AeydCbxV497H\/xtJiEqUuqhMDcoUpUhlJmWqa4rMM6GruIYyXJmudI3xclLXlLFBEYoSmQrlIpIh0SREonj39zmt0zr77DPtca21fz6evdZ61jN+n9P+7Wf6P+v8pf9EQAREQAREIIIE1jH9JwIiIAIiIAIRJCCBi2Cj5qxKykgEREAEAkxAAhfgxlHRREAEREAEUicggUudnWKKgAikTkAxRSDrBCRwWUesDERABERABPJBQAKXD+rKUwREQAREIHUCVYwpgasiKAUTAREQAREIFwEJXLjaS6UVAREQARGoIgEJXBVBFVYw1VYEREAEwk9AAhf+NlQNREAEREAEkhCQwCWBIi8REIHUCSimCASFgAQuKC2hcoiACIiACGSUgAQuoziVmAjknkCzZs1yn2kB5yje2Wz8zKYtgcssz8CmVt4\/yvL8\/RWpShh\/eN1nhkCq3ImXzPlLlfje\/64q9\/74ieG9d4n+PHvvuPLsd\/h5zu9f2X1FcVJ9R54VxeW9XPAJSOCC30YqoQhUm8DcuXMt0XmJ8MWd+A4\/731lV8L64\/PsxeHee8e958+VZ+8dV57xx3GPn+d4xr8yR7jy4qT6rrI89T48BCRw4WmrTJRUaRQ4Ae9LPxEDIsG7RP\/EZ8IQNtGf58R3hMMv2Tv8PEcYwnrPXBOf8Ut0ifGIgx\/huPLMPY57\/LjnyjP3OO7x495zPOPvPesaTgISuHC2W8ZLzT9oEuXqOZ6TOd7j779yj8Pfczz7nd+\/onvi8J6r53guz3lhvKs\/nOfnXb13PHPPFcc9jnsc9zju\/Q4\/z\/n9uff7e\/fe1Xvvv3KP88Jw5dlzPOfS5fsL3as311zWW3lFl4AELrptW+2a8cXCl5zneE5MBD\/ee\/7eM344nnnHlWe\/w493VXGErUrcxHDEwY88uPLsd\/jxDse99457nP+ZMDjPjyth8OPKs9\/hx7vKHOGSxUv0ryydit6Tlt9VFDbxnT+e\/97iASl3\/FLyP+8T\/Upe+m4SwyTG854Jh+OZ6FyTOd5ly5EfZchW+ko3dwQkcLljHficKvtHnewffmVxKqq0lx7XxHDppFvVuInhEp8Ty5Sp51zkQx5+V5Wye+3gj+e\/T0yD8LxP9K\/sOVm88tLBP5mrLI9U3ycrW6ppKV7+CUjg8t8GoSiB9w+faygKrEJmlQB\/BwhPdTNJNV5180knPGX0HOlwz1UuLQJ5iSyBywv23GfKl1HiP1Se8a9Kaaoarqpp+fMmbf9zVdKoKAxpVfQ+1++CVB6PdSIDysi7RP9kz+WFJT7vvDjc41fes+dPGMJ6z1W9JsYjDfyIz5Vn7nHc48c9V565x3GPH\/dc\/c7z4yoXPgISuPC1Wcol5h8u\/5g9x3N1EyMO8SuL54UjrOfwqyxedd+Tppe+d8WPdLh6ft4VP95Vx3lxuXrxufLsd\/iRLtdk\/ryryCXGqyhsOu8S86Gs+FUlTcISjqvf4YcjHc+fe\/xw+HlX7j2HH46wnh9XnvGvzBGO8Dju\/eF5xh\/HfVXf+cPpPtwEJHDhbr+S0lf1hn\/onvPHwc\/\/zL3n513xw3nP3hU\/z\/n9uPc7LwxX\/Ll6zv\/sv0\/23vPzroT3O8+fq9+fe\/xw\/vvKngnrOcJ6zvPzrp4\/V8+Pq\/fsv3LvOS8Mz9z7HX5VcXyJ4whLfK4VOcL4XUVh\/e\/8cfz3ycIk8\/PH4b68MH7\/yu5JB5csHP646r7zwvvjwhfnvdM1+AQkcMFvI5VQBCokwJew5yoMqJdpEfAYc00rIUXOGQEJXM5QK6MwEiiML7MwtozKLAKVE5DAVc5IIURABERABEJIQAIXwkZTkUVABEQgKASCXA4JXJBbR2UTAREQARFImYAELmV0iigCIiACIhBkAhK4ILcOZZMTAREQARFIiYAELiVsiiQCIiACIhB0AhK4oLeQyicCqRNQTBEoaAISuIJuflVeBERABKJLQAIX3bZVzURABEQgdQIRiCmBi0AjqgoiIAIiIAJlCUjgyjKRjwiIgAiIQAQISODy1ojKWAREQAREIJsEJHDZpKu0RUAEREAE8kZAApc39MpYBFInoJgiIAKVE5DAVc5IIURABERABEJIQAIXwkZTkUVABEQgdQKFE1MCVzhtrZqKgAiIQEERkMAVVHOrsiIgAiJQOAQkcJlva6UoAiIgAiIQAAISuAA0googAiIgAiKQeQISuMwzVYoikDoBxRQBEcgYAQlcxlAqIREQAREQgSARkMAFqTVUFhEQARFInYBiJhCQwCUA0aMIiIAIiEA0CEjgotGOqoUIiIAIiEACAQlcApCKHvVOBERABEQgPAQkcOFpK5VUBERABESgGgQkcNWApaAikDoBxRQBEcg1AQlcrokrPxEQAREQgZwQkMDlBLMyEQEREIHUCShmagQkcKlxUywREAEREIGAE5DABbyBVDwREAEREIHUCEjg4CYnAiIgAiIQOQISuMg1qSokAiIgAiIAAQkcFOREIHUCiikCIhBQAhK4gDaMiiUCIiACIpAeAQlcevwUWwREQARSJ6CYWSUggcsqXiUuAiIgAiKQLwISuHyRV74iIAIiIAJZJRBxgcsqOyUuAiIgAiIQYAISuAA3joomAiIgAiKQOgEJXOrsFDPiBFQ9ERCBcBOQwIW7\/VR6ERABERCBcghI4MoBI28REAERSJ2AYgaBgAQuCK2gMoiACIiACGScgAQu40iVoAiIgAiIQBAIhFXggsBOZRABERABEQgwAQlcgBtHRRMBERABEUidgAQudXaKGVYCKrcIiEBBEJDAFUQzq5IiIAIiUHgEJHCF1+aqsQiIQOoEFDNEBCRwIWosFVUEREAERKDqBCRwVWelkCIgAiIgAiEiEDiBCxE7FVUEREAERCDABCRwAW4cFU0EREAERCB1AhK41NkpZuAIqEAiIAIisJaABG4tC92JgAiIgAhEiIAELkKNqaqIgAikTkAxo0dAAhe9NlWNREAEREAE4gQkcHEI+l8EREAERCB6BHIncNFjF7oavfbaa\/bbb7+FrtwqsAiIgAikQkAClwq1kMUZN26c1a9f3\/bdd1\/bZJNN7PLLLw9ZDVRcERABEag+AQlc9ZmFJsaSJUvsvPPOsx49ehj3FPyPP\/6wwYMH28EHH2z\/+9\/\/8AqDUxlFQAREoNoEJHDVRhb8CKtWrbJhw4ZZ8+bN7e6777ZYLOZ6bx988IGdcMIJrjf3wgsvWJs2beyss86yxYsXB79SKqEIiIAIVJOABK6awIIe\/KWXXrJdd921RLj2228\/e++992zy5MnWunVrGzlypH366ad24YUXuqoghDvuuKPdcccdtnr1auenDxGIFAFVpmAJrFOwNY9YxRGtXr162QEHHGCzZs2y7bff3p544glD8BA2f3Xr1q3rBO3DDz90Q5VLly61vn37Wtu2bY2FKP6wuhcBERCBsBKQwIW15daUe9myZTZgwAA33Dhq1CjbeOON7ZprrjHEq2fPnmtCJb80jw9hjh8\/3kaPHm3NmjWzmTNnuqHMww8\/3HDz5s1LHlG+IiACIhACAhkQuBDUMoJF\/PPPP+3hhx82hhdvuukmY\/FI79697bPPPrOBAwdazZo1S9WaebnytgggZiw4GTJkiNWuXdvGjh3rXMuWLQ3xXL58eam09CACIiACYSAggQtDKyWUcdKkSW6e7eSTT7aFCxda586d3TwbgtegQYOE0GavvPKK7b777nb99deXeed5rL\/++nbRRRfZxx9\/bAglDkFEPJvHe3qk\/ddff3nBdRUBERCBwBOQwAW+idYWkN4Z82xdu3Y1VkRutdVWNnz4cEPwdt5557UB19wR\/ogjjjAWmhD+2WefNXpya14nvTRq1Mj1DBG06dOn21577WXz5883xLR9+\/aGX9KIKXoqmgiIgAhki4AELltkM5juL7\/8Ygw7sliEebaNNtrIzbOxsOSkk04qk5MXfqeddrLnnnvOvPDvvPOOrbfeemXCl+exxx572Ouvv+5EtGHDhvbWW29Zhw4djDy\/\/\/778qLJXwREQAQCQUACF4hmKFsI5thw9KS22247GzRokK1cudINH9IzQ\/A22GCDUhG98Ntuu60L\/\/vvv1cYvlTkch5isZgTNPJk8UqNGjVsxIgRxrAlw5eUqZyo8haBLBNQ8iJQMQEJXMV88vKWYcCOHTsajqHB7777zvbcc0\/Xm0LwGsZ7U4kFIw69K8LTu6osfGL8yp7pBSKq3upM\/+pNTIFVFl\/vRUAERCDXBCRwuSZeQX7ffPON6y0x7\/Xmm28arnHjxm6IkHv8E6P74yByf\/vb3yoMnxi\/us\/e\/rqJEydaq1at3Kbxbt26uf13H330UXWTU3gREAERyBqBigQua5kq4dIEfv31VzfHtsMOO7jhv1q1aln\/\/v2dY1Ujc16xWKxUJC8OgsOQoReH5f7JwpeKnIGH\/fff32bMmGFsLdh0003dhvJddtnFrcT86aefMpCDkhABERCB9AhI4NLjl1Zslt2zaKRFixZuzoxl+WzOpieEQWQcG7f9mSTGYQ7MHycxvD9upu+Zj2Nrweeff+5MfzEHOHToUGMOUKa\/Mk1b6YmACFSXgASuusQyFP7tt9+2vffe21j2\/9VXX7l9apjJwrzWNttskzSXxDiY1poyZYozyVVenKQJZdhzs802c6a\/KN8+++zjjDf37dvXzRtOnTo1w7kpOREQARGoGgEJXNU4ZSzUt99+6wwhs6ds2rRpxr6z++67zy3BR\/CSZcQ+NIYd27VrZ\/44zLmxECVZnHz4YeQZkcb0V5MmTdzm806dOpWIeD7KpDxFQAQKl4AELkdtv2LFCmNZPcvrseDPfjQs+jPHduaZZ9o665RuCsLjiMMQJvNsbAtgbq68ODmqSqXZYPpr9uzZxhArqy+9YVhWYTIMW2kCClDoBFT\/CgjwI\/Koo45y24YqCKZXcQKlv1XjHvo\/swSYM3v88cfNs+v4888\/G6sOESnmqbD9mJjjmDFjXPjEOJ5oJIuTmEa+nzfccEO3SIZFL5j9QqzZy8dCmqKionwXT\/mLQCgJMDpy0EEH2TPPPGOM\/ISyEjkstAQuh7CVlQiIgAiIQJYJ+JKXwPlgZPqWnlidOnXs2GOPtXnz5jkDya+++qrh37Rp0zLZvfvuu8acVffu3V144uy2225WUZwyiQTMg315bE7H4DP2Mr\/++ms75ZRTrF69eoZtzIAVV8URgcASGDlypB1zzDHGMP8555xj559\/fmDLGpSCSeCy2BLHH3+8sSeM+TXmn1hliIAlZrlgwQK38IRFJKyKrF+\/vttfxh4z7D8mi5OYRtCfvRMPHnzwQVt33XXthx9+sKOPPtoZcg562VU+Ecg3gTvvvNMZPOdYLObh77777jLz9vkuYxDzl8BlsVXYjE3yTApjx5Evdp49h61I5uG8hScIIQtP2FfG\/jJcYhwvbv6uqedM\/ei9zZkzx2KxKoR\/cgAAEABJREFUmLFvbtGiRaknqJgiUAAEWGh2wQUXGPP5t956q1u8VQDVzkgVJXAZwZg8Ec5Y4w3H2nD1O4YpWR3Zt29f18tj4QkLMhC8TTbZxB80cvcMz3oHsrIyNHIVVIVEIAMEELSLL77YBgwY4EY9HnjgAbv00kszkHLhJCGBy2Jbs0Se5L0r9ziOoGGebe7cudamTRt7+eWX3bwcFkB4XwiOuUnq6V25l4s+AdWwagQY3TnuuOOMaQp+DGIA4tRTT61aZIUqISCBK0GR+Rt+gZFqLFbajiSbs9m4fc8997jN0F27diVYJB09UyyucCKCv4LlsfGH0b0IFCIBpjZ69OhhbC\/C9N7YsWONfW+FyCLdOkvg0iWYYvzhw4fb2Wef7YYeUkwiFNE++OADY3Uok+OhKLAKKQJ5JMDiqwMPPNAmTJhgDRo0MObvMWyexyIFKOvqF0UCV31mVY6hXoq5iXGAxWKle7FiAxU5EVhLgFGOLl26uHMfsS2LuGH+bm0I3VWXgASuusQUXgREQAQyTOCzzz4zDix+\/\/333TmLzNNj9SfD2RRcchK4LDZ5yHopWSFRHoPy\/LNSCCUqAgEmMHu2Wa9eW9vKlQ1sjz32sMmTJ1vjxo0DXOLwFE0CF562UklFQAQiRmDKFLO99zabMWN969Jlgk2aNMkw9BCxauatOhK4LKJXL0VzcFn88wpW0ipNtQiMG2eGO\/hgs2XLzI44wuyBBza1xC1F1UpUgcsQkMCVQSKPTBKQyGeSZmGm9csvv0Sq4o88YnbkkcXu11\/NTj7ZbNQosw02iFQ1A1EZCVwWm0Ff7uXDFZvy2ejNWgJXXnmlM8y92WabOYsenBDv\/e2sDRWeu7vuMuvd2+yPP4pd\/\/5mDz1ktt564alDFkqatSTXyVrKSrjcJfKFhMb7MorFSm8TKCQGqmtqBLDfesMNNxhWPZYuXWrYZNxnn30Miz+YsGIxxurVq1NLPA+xbrrJjAMA\/vrL7Oabi93gwWb6p2FZ+08ClzW0SrgiAhK+iujoHdbzr7\/+egdir732spdeeskwRM7qwi+++MIwYcWesS222MJ69eplHMnEYcIuQsA+ELRLLrF4D9Rs3XXN7r\/f7B\/\/KHYBK2rkiiOBy2KTBuVLPItVrDRpMagUkQIkEKCn5lnPv+WWW2zatGm23377GYbIv\/nmG5s1a5bRu9t9992Nnt2o+ATWyfGJLMTugAMOcOE4gioh2bw8rlplhgnJ2283q1nT7PHHzU47LS9FKchMJXAF2ez5r7SEL\/9tELQScHwSB3n6ref369evTDFbtWplAwcOtHfeeccwWE5vDnNWq+JqQk+vb9++xkG72EAlHKd0lEkkBx4sIOnRw6yoyGzjjc3GjDE7+ugcZKwsSghI4EpQZP5GX+LlbxPIPG2lmB0CuUmVebbjjz\/e7r333nhPp6ZV1Xo+Ry9ddNFFNnHiRKN3N2zYMMPAN0dVYQN10KBB1rp1a+vQYaldcYXZW2\/xN5n9Oi1bZnbQQWbPP29Wr57Fh1jN4p3L7GesHEoRkMCVwqGHXBGQ+OeKdLDzYQsAzm89f9y4cSlZz8c48RlnnBHvKY2xxYsX25NPPmm9e\/e29u272Rtv1LMbbzRr186sQQOzk04q7lHRq1q5MrOMFi4023dfs6lTzbbe2uJDrMX5ZjYXpVYVAhK4qlBKMYy+xPm1\/JejF4vF3FUfIuAR8CznJ1rPZ77NC5PqlQ3TR8fHA1l88uqrzxoWQ1iSv8MOZhwiP2KEWffuxY4e1uGHmz38sNmyZRXniEhuu63ZnXeWDccWAN5tuKFZnTpmzZsXi9yOO5YNWyg++a6nBC7fLVCg+Uv8C7Th11Qby\/mdO3eO926mOZdN6\/msXMQcFkvyP\/nEbNYsM+47djTDrVhhNnasuQ3X9eubM511xx1mX3+9prC+y9KlFp\/3M0Ms583zvYjf\/vBD8btatcxGjzYnqlttFX+h\/\/NGQAKXRfT6ElcPLot\/XqFNmmX+7GfjrMAWLVoYjg3cubKe36pVsUAxhIibN8\/svvssPndnbhn\/66+b9e1bPLxI2IEDzd59l7\/lYuR165o1amTG0v9in7Kfm25qhliWfSOfXBKQwOWSdqbzCnF6Ev8QN14aRWeJ\/97x7hTHw2A5nzPPcKx6TCPZtKIyT3bmmRafuzNbsMCM4ctjjile+fjRR2aDBpm1bWs2fnxxNlgdoQf4zDPFcYp99RlEAhK4LLaKvsT51as5uCz+iYUq6enTp9u+++5r3377rXXt2tVefvnleC+nvnNBqQjzcSeeWGwbkrk6hi7POMOsaVOzzp3XljI+vWdduphdcIFZxExlrq1kBO4kcBFoxDBWQeKf91bLaQFYGYnlETZmH3HEEcZz7dq1c1qG6maG8ePDDjMbNqx4bo3FI\/40WGgS12q79lq\/r+6DREACl8XW0Je4enBZ\/PMKTdKPPPKIHXnkkbZixQrr06ePYXlkA9QjNDVIXtCWLc369jXDSsn\/\/pc8jHzzS0ACl1\/+BZu7xL8wmv6uu+5ye9H++OMP69+\/vz344IO2HpNYEan+1VebNWxY8YKTiFS1dDVC8iSBy2JD6UtcPbiq\/nlddtllhttuu+0Ms1PjvRUNVU0ggOGwKXn++ee7UzVuvvlmGzx4sMVisQCWNPUiYYKLHtyECWYvvph6OoqZHQISuOxwVaoiIAIiIAJ5JiCBy3MDJM8++r7q3a5t49vjXYBbb73VcJ9\/\/rlbXXjooYeaZ2cRA8IM8a2NEew72vaSSy6xAQMG2Lrrrmv333+\/\/YPzYYJd7JRLx4rKeHO5jd0pJ6KIWSEggcsK1uJE+YfOXSwWrWEZ6lRVJwYVk2IYDzHwQmGmqnnz5sbRL\/PmzbOhQ4caR8A0atTITjnlFHv22WftV8zUexECdsWi\/6mnnmqIds2aNe3xxx+30wrgfBgsn0Rg3UzA\/prSL44ELn2G5aagL\/dy0bh5Gd7GYoUp\/pxEffbZZ5vXy3nggQcMR2+N4104z4zjYDj3rGXLls54cFFRkVuNuNlmmznR43w0TF7B0e\/ydY\/wdu\/e3SjnxvHJqTFjxhj2IPNVnmzkS0\/tqqvKphyfOrXHHis2AbaOvlXLAsqTj5oiT+ALJVuJfNmW5miYE044we67775SR8PQ8\/FCrxP\/luRAz4EDB9rs2bONoUvOPevYsaMRHyHk3LPGjRubd+7Zxx9\/7EXP+XXZsmV20EEHGYtj6tWrZ5SPnmfOC5LlDL3N3f5sfvzR7IUXzDDr1b+\/WYH+ZrMg\/ieBy2Kr6Mu9fLiFysZ\/NMymm27qzjE76qijyge15k2zZs2Mc8+w2fj999\/b8OHDrWfPnlarVi3zzj3DpuO2225bEs5jvCaJrF3oRXaJf\/NTtq233toZT27HuTRZyzFYCbPR++CDzf7732CVK7XSRCuWBC5a7Rm42nhfsrFYLHBly3WBvONhJkyYYJxdNmnSJMPocHXLUb9+fTvppJPcoaALFy600aNH25lnnunm7ebOnevm7Ui3YcOGLhxDhfT6qptPVcIzT9ipUyebOXOmNY\/PHSJyOxbY+TB77VVM6o03iq\/6DA4BCVwW20Jf7uXDLTQ29HI6d+7sejeZPBpmww03tMMPP9wNd2LjccqUKW5D9fbbb2+I34gRI4x5MYYNCcf5aD\/+GB9TK79pqvyGoVMMJ8+ZM8cNk2I0easCPB+mQ4diZAjc6tXF9\/oMBgEJXG7boeByKzQhS9bAicfD0MvJxtEwLMlHcNhQ\/emnnxqW+7ln3o4FIGPHjrWTTz7ZWKRCOBapfPPNN8mKXKnfW2+95Qwnz58\/3xBuDCdvvvnmlcaLYoBGjcyaNDH76SczTh+IYh3DWicJXBZbrqIv9379+hm\/eLOYfaCTrohNoAtezcIhMoiJ\/3iYXB0N06pVK9ebQ1ARWRa1dOvWzVjA8vrrr1vfvn2NHhfhcCxoYT6vsioiZmxnWLJkifXo0cMtLNlkk00qixbp914vbtq0SFczdJWTwOWhyV588UW77bbbjF++xx57rH311Vd5KEVusuRQS1YAbrTRRrnJMEC5lHc8TMpFTCMiw6LM0zEfx3DpE0884WxEYtH\/o3i3Azdo0CA31OgtaGElJPva\/NliOPmQQw6x5cuXu\/m9J5980jbQBjDTPJz\/ryQ49xK4LLaF10tJzAJhGzJkiLFXiI2wTM6zH4ovjcSwYX9u0qSJ8YVJr8FfF49NLBbze0fm\/vnn\/7BjjjnHOB6mV69erpeDmAShgszHsQKT+Tjm6SZOnOhWc1544YW25ZZbGr09b4N5w4YN3d47\/j5Z7XniiScaVlUIW1RUFCnDyem0jSdw6sGlQzHzcSVwmWdaJsXEX8Hrr7++W8rNvqXevXvbb7\/9Zli0QOj40vG+\/MskFEGPP\/\/8M3K1GjnS7Igjaljt2lPtggv6G70e2jyIFaX3hXFnHHNyX3\/9tbFQhSF0DD8zDIn1FP4+n3nmGbdBH4sqhI3FovnjJJV22nlni\/9gNfvsM7OFC1NJIetxCjIDCVwOmr1OnTrG0vDErDC\/hKAxlLVX\/CcgE\/YsAmjfvr3hh0uME\/ZnFjWwxJ0FEezh4kuU3sGXX34Z9qq58t91l9nJJ1u8l2PWvfuGdscdg509RvcyBB+0C3OGt9xyi82ZM8ctVKHnxhAzvXDEjSNvQlCVnBaRE4D22IPTM8xYTZnTzJVZuQQkcOWiSf\/Fv\/71LzeEwwo2jOcef\/zxxhd8Ysp7xP9lMOk\/fPhwY0iIFWod4rPWOMSAjb2JccL2zAbnK6+80lg9yNJ1ys9GZ0Sd3gFCx4IFVvrhMGVFmDC5m24yO\/\/84i+5m28uNtsU9k4Oi0+eeuopN+eGtRKJW\/l\/kfF\/su6lBM5hCMSHBC5DzZAsmcsvv9yY0P\/nP\/9p\/AJ+9NFHjU2w9FgS59tisZibtGe1HfYHa9SoYTjEgKFLRGDlypXJsgm0H8Oto0aNMuwp3nDDDW44lvkf7C0ibsz\/MExLXdmwzF4tHKv74MR8UKArGC\/cX3+ZXXKJ2YABFu+tmd1\/v1kUjecHZQ4xjjyQ\/8cHYVy5JHAOQyA+JHBZbgb2HF1\/\/fXmzbetWLHCzbdhVonhSQTAXwSEkOXaH374oeEQA34582Xfpk0bGzdunD94oO\/ffvttY7iLRRasFMVmIlsjWMHHqj6GvJj7gQNixzL21q1bGw5jw4g6PTtsGiKSLG4IWoVXrTI79VSz2283q1nT7PHHzQrAeH7QmiEQ5aEHt078GzX+Z2+\/\/x6IIhV8IeLNUfAMcgIAo7h8kb\/55pvGHBtDlcy3YcPv\/fffL1MGLFHgEAN6OQwVsXmXfUx84bOsu0ykgHggVmeddZar57Rp04y5RsSLOUUEL1kx69at68xNsa0AhyV9lrVvsMEGznAvIkmvDnuMWNBIlkau\/Ti1pnt3s6Ki4gUGY8aYcTZY9cuhGFEgEP8TjizQLCIAABAASURBVI\/QmMV\/w9rMmVGoUfjrIIHLcRvuueee5s23YY\/w1Vdftd12280NT7JkO1lx6OXMmDHDhgwZYsxbsT9pl112cSsxM2V2KVm+1fXz906HDRvm5h9ZTk7vFbGix1bVNLGkjyjyQ4AVezvttJMxF8nydXp4Xbt2NYZ8V66Md6GqmmgGwy1bZnbQQWbjx5vVq2dxETY74IAMZqCkQkmAXhwFj\/+u4yKXZwISuDw0AF\/0LB7xz7cx18b8HMNyyQzjMkdF74VN04gGy+v5ssd6PAKQ70UZbCBmno2h1J9\/\/tnoaSJslC2duRt6dtSX4VqvV8cwLoaK+\/Xrb40bxyzeWbQkneCstex335l16WI2darZ1lub8WVWQMbzs8Y1CgnnYx4uCtyyVQcJXLbIViFdNnoz38aQHILgn2t7\/vnnDZeYDHN6iAbzW1iMZ59S3759jZ4hJpkSw2f7+b333jOsyWPQd968ebbrrrsavVIEr2nTphnN3uvVMQR6zz33xEVmkC1Zsq7FO4sW79DG5\/vMhg83Y+gwoxn7EotXMV5fs5kzzZo3Lxa5AjOe76Oh20QCHTr8FR+mnGm\/\/fZg4is954GABC4P0BOzZOk8gsBcG72gTz75xA477DDnWFFIry0xDkLCgg1WHjZp0sQ8oWGuKhd7ylgEwjwbwsrGYISXIVSEF8FLLG8mn7F7ePbZZ9vIkafY7NlmHDLJMOHrr5v16WO25ZbmenVx7c1kti6vvfc2mzPHrG1bs9deMytA4\/kZZRq1xPjRs2jRfjZ69GmRNsEXlnaTwFXWUjl8z1wb52ohFMy14dgTxopLhid\/wlx5QnkQQBZdYDWeoTtWGyKS9AyxkJIQPO1Hhk\/pQTaP\/0tmno3hVoYQEWHKyEbhtDOpRgItWxbvN5s\/3+yJJ8z2398sPkLqenW7725OiO64w2zp0uSJLl5sLixzaclCgJweIqIW7ygb+ey3n9mkSWYFajw\/GSb5rSEQi8Xc4ioeWWDFVS5\/BCRw+WOfNGf\/XBuigXh4822eqPDsj8yZYP3j3Rj2lrGnjMUegwYNcpuqWbnpD5vOPb1MxJYhUcSWYVXyRPAQ43TSTjfuBhuY9expNnGiuSNL4jicAL37rhnC1LixWa9exYtB\/Hl9\/bW53h6rIT\/4wAznf48AMsfH3qZHHine78ZOjY039ofSvQisJYBVIp7e4I+GG7m8EZDA5Q19xRkz5IdDPLBswvJ6\/7Bgsl+HHMOCoLEAY+eddzbsCrIVgRWHzPNVnGP5bxGxgw8+2Jhn48RohJb5QQSPRS7lx8zPm3jn0gYPtnj9raRXxx75UaPMrXRs0cIMqyOIl1fCWrWKrZB4lkg8f\/+VHttttxXvd\/P7V3CvVwVIAAtEVFsCB4X8OglcfvlXKXe2ETDfxp44NkhzZheCx3wbG6gTE9l3332NMCzEqF+\/fnw4bZKxQAMDuolhK3pmAQvDjizLf+GFFwwr9AyfsqKRI1MqihuEd2y89np18WlNu+wyswYNzD7+2AyrI6efvraUl15avGCElZFFRWv9dScC1SXQrl07t0WG6QbM9FU3vsJnjoAELnMss5pSLBaLD8H1jA+\/fWSY8qoZ\/\/auaL6NuTAWYmAwl+FL5srYNF1ZIbEWQq8RR++MrQjEZR8bi18QvPWwLFtZQgF7v\/32xb02hiSffLJ4D5vf4gjLu487zgyHma1FiwJWARUnNASYC8fqEP+WWHSVcsEVMW0CEri0EeY2AebbWECCVRPm2zBizHwbG6ERvMTS1KlTJz5cN9jYKD6AbktiAN8zG8hZnckcG45N5Cx8IS6brukN+oKH8rZGDXPWRiZMMDv88NJVwEAyjuFM5vBKv9WTCFSdgDdMmWwqoeqpKGS6BCRw6RLMU3zMVnnzbfxaZEEKQ5b77befs2GZWCxWVrLvLtGfZ3pmbEvABBgrMtm2gGOOja0LmAkjXNQdC1Fw11xjVlRUPGQZ9TqrftkhoIUm2eFa3VQLWOCqiyqY4Tt37ux6Zxy1s\/nmm9srr7ziTH+xR22xfxVFkuL\/8MMP8bmoAYZAsmgEqyFsN2CODccqySTRIu\/Fqss2bcwuuMBs9erIV1cVzAIBT+DowSUaVM9CdkqyHAISuHLAhMmbOTJMf9ETY1sBZWePGqa\/mEtLNOO1atUq895jGoxnhjsxrcV83frrr2840ilExxTj0KHmzH9hGaUQGajO6RHAig8G1lmoxTx4eqkpdqoEJHCpklO8giagyouACASfgAQu+G1U5RIyxEiPbdasWcYy\/qVLlxqLRbxl\/iT08ssvlwxhLlq0yNgjxyIS5vO22GILgsjFCXTqZNa7t7lz3uKP+l8Eqk2AY7GIxDAlV7ncE5DA5Z551nNkaJI5taeeesoYKvE2ajdr1sxYFcn8GmfNPffcc4bgMQdn+q8MgVtu0abuMlDkUWUC3jxc2Q3fVU5CAdMkIIFLE2CQox911FHGvNqQIUPM2wNXq1Ytt48OkcMySZDLn4uy1axpFtd923DDsrnRocXiCe9r1y77Xj4iUBEBbRWoiE5u3kngcsM5b7mwWITN2Vg++eKLL+yuu+4y9tGxUTxvhQpQxhhr\/vxzc0ftJCvWGWeYffqp2ZFHJnsrPxEonwAWiPhhydYbViyXH1JvskUgigKXLVahTvfLL7905ed4G3ejj0oJ3H23WZMmZo89VmlQBRCBMgT4EYnIsU1g+vTpZd7LI\/sEJHDZZ5z3HDjiht4b5rswv5X3AoWkAKtWmfG7YPTokBRYxQwcAfaSHhnv\/nOGYeAKVwAFksAVQCNj5YS9bk2aNCmZiyuAaqdWRV+sHj2KH55\/3gzzXcVP+hSBqhO4\/PLL7emnnzZvPq7qMRUyEwQkcJmgGPA02ABOEVldyVWuagS22cYMiybLl5u9+mrV4iiUCIhAcAhI4ILTFlkriQQudbQchEpsDVNCQa4SAnodMAISuIA1SDaKI4FLnaoncM8+a\/bXX6mno5giIAK5JyCByz3znOcogUsdedu2Zn\/7m9n8+WYzZ6aejmKKgAjknkCoBC73eKKRowQu9XaMxcy6dSuO\/9xzxVd9ioAIhIOABC4c7ZRyKbFHiUXz2rVrW8OGDVNOp5AjegejjhlTyBRUdxEIHwEJXPjarFolxg4lEZo3b26xWIzbAnWpV3u\/\/czivw\/svffM5s1LPR3FFAERyC0BCVxueec8Nw1Ppo8ce5UHHliczrhxxVd9ioAIBJ+ABC74bZRWCSVwaeErieytptR2gRIkBXWjyoaTgAQunO1W5VJL4KqMqsKALDRZbz2zSZPMli2rMKheioAIBISABC4gDZGtYkjgMkO2Xj2zDh3M\/vjD7MUXM5OmUhEBEcgugWAIXHbrWLCpY39y7ty5ts4669h2221XsBwyVXENU2aKpNIRgdwQkMDlhnNecuEEAU4S2GqrrWzDZCd65qVU4c0UgatX709bvPh\/xo+H8NZEJReBwiAggYtwOxfI8GTOWnD77c0aNdrVXnihpU2ZMiVn+SojERCB1AhI4FLjFopYnsCxBy4UBQ5BIbt1O9SVcrSWUzoO+hCBIBOQwAW5ddIsmydwOiYnTZC+6IevMWvy7LPP+nx1G1oCKnikCUjgIty8H3\/8saudBM5hyMhH+\/btncmzefPm2axZszKSphIRARHIDgEJXHa4BiJV9eAy3wysSD3ssMNcws\/J+rLjoA8RCCqBLAtcUKsd\/XItW7bMFi5caBtttJE1btw4+hXOYQ29Ycoxsr6cQ+rKSgSqT0ACV31moYjh9d522GEHGVnOcIsdeOCBbtvFW2+9ZfM5KC7D6Ss5ERCBzBCQwGWGY+BS8QQuzPNvgYO6pkC1atWy\/fff3\/766y8bJ+vLa6joIgLBIyCBC16bZKREEriMYCw3EQ1TlotGL0QgMAQkcIFpiswWRAKXWZ6JqXXv3t2ZQJs4caL9\/PPPia\/1nHcCKoAImEng9FcgAiIgAiIQSQISuEg2q5l6cNlt2C222MLatWtnK1eutJdeeim7mSl1ERCBlAikKnApZaZIuSHw559\/2meffeZWT7KKMje5Fl4umocrvDZXjcNFQAIXrvaqUmnnzZtnv\/32m9v\/tvHGG1cpjgJVn0CPHj1cJOxSrl692t3rQwREIDgEJHDBaYuMlSTww5MZq2l+E2rZsqVtv\/32tmTJEnvjjTfyWxjlLgIiUIaABK4MkvB7SOBy14aHHHKIy+zCCy+0q666yoYMGWIjRoyw8ePHGxvBOZNPqywdIn2IQM4JSOByjjz7GUrgss\/Yy4He2+abb24zZsyw66+\/3i6++GI76aST7NBDD3WLUJo1a2abbLKJmw+tV6+etWrVyvbee29j\/o5wF110kQ0cONCGDRvmHOa\/pk6darNnz7Zvv\/3WmE\/18tLVEdCHCFSZgASuyqjCE1ACl5u2QogeffRR++GHH+yyyy6za6+91hCsE0880Q4++GDbY489bJtttjFvHpRwH330kb3++us2duxY19MbOnSoDRo0yM466yzn2F+3zz772E477eTmULGagi3RNm3aWJcuXaxnz5527rnnut7iHXfcYSNHjizpLc6Lz72qt5ibtlcu4SAggQtHO1WrlBK4auFKKfDy5cutT58+rod19dVX20033eREJ3GI0hMdFv1gt\/L999+3V155xR5\/\/HG76667SkTxhBNOMBzC2LZt2xJh\/P33311P7sMPP7TJkyfbk08+affcc4\/rLfbt29d69+5d0lts2rSp6y3WrFnTiSOiiFButdVWTnDnzJmTUl0VSQTCSqCMwIW1Iip3MQF+wS9YsMA22GAD44ut2FefmSbAnNvnn39uu+22mw0YMKDS5BGdRo0aGaJDT6xXr14lPTFEkZ4Yjrm7t99+2zxhxN7l0qVL3dlzU6ZMMVZsDh8+3IjTv39\/J3DdunWzjh07GotettxyS\/vjjz9KRJGhzm+++cZeeOEF8+YLKy2sAohARAhI4CLSkF41+HLkS5HVfeuuu67nrWsGCTBP9tBDD7kfEQ8\/\/LDVqFEjg6mXTapu3bpJ5+4GDx5s5E95GC5FzJi3W7FihSFq9BYRw5NPPtkliiCz8MU96EMECoCABC5ijfzUU0+5Gi1btsxdc\/sR\/dwWL15sZ555pqsoAsOiEfew5oP3rKJ8\/vnnbfr06Yao\/PTTT2ve5uZCb9Gbt2MhS1FRkVvYQu4PPvggFzkRKAgCEriINTO\/4KmSNh5DIfOOBR7fffedE4wLLrigTAYffPCBW0V52GGHWfv27W277bazTTfdNO+rKOlx0qNH7JgLLFNweYhABAlI4CLWqEcccYSrEULHij73oI+MEPjvf\/9ro0aNcqsii+K9onXWKfvPh+FEVlEy37XnnnsaCz9q167t8k9lFSVzqczdtW7d2jp37mxHH320nXPOOXbllVe6eTh\/b3Hu3LlWXm8RoSUutjP\/\/e9\/u\/IE7UPlEYEAgFtIAAAQAElEQVRMEyj7LzTTOSi9nBJgvgVHpnfeeadbrce9XHoE+MHAwhJSYWn\/tttuy20Zt+uuu7rl\/94QpSc6CAs9J3p4kyZNckJ5991323XXXVeytSCZMLJghEVDs2bNsldffdWefvppu\/fee+2GG24o2XPn9RYpE73F9ddf384777wyZbviiitcT\/K+++6zRYsWlXkvDxGIGgEJXNRaNF4fehd8AbJJmGXkrMyLe+v\/FAmwaOf00083VjOyQfuUU06pdkqIjr8ndswxx5TpiSXrjZE3+SJwVV1FyfA0Pb\/EQu68885uS8Evv\/xiiHTiez2LQHgJJC+5BC45l9D78mu9X79+bsk4X6assgt9pfJUAXpM\/EioX7++szaS62Iw7MlilkQLKCxyKW8VJVZVkpWToU38\/\/Of\/5gWIkFCLsoEJHARbt2bb77ZTjvtNPv111+NvVIsG49wdbNSNWxJst+MxNmY3bBhQ24D7egtYgElWSFZ+NI5Ppf3448\/uqHOZGHkJwJRISCBi0pLJqlHLBYz5lvowfGFhn1EvrCTBK3MqyDfM8Tbp08fY\/M8VkbYnB0FEPTuqcftt9\/ufvxwLycCUSQggYtiq\/rqxNJwVv8deOCBzrrFAQccYCxz9wXRbTkEbrnlFnvttdeMubMozVnxN7DXXnvZwoUL7YEHHiin9vIWgfATkMCFvw0rrQFDVtgw3H333d3GY8SOJeuVRizgABhFHjhwoFt1iAhwEkCUcGAcmvog4ti7xPGcFadERSBPBCRweQKf62zZizVhwgRr0aKFYbiXpeWspst1OcKQH0vz2WqBgeSzzz47kjYce\/ToYeytw6QXqzdxYWgblVEEqkNAAlcdWiEPyyrAF1980TjChROojz32WLfKMuTVynjx6bm98847bpM2pwRkPIMAJBiLxUqMRN94442GW7VqVQBKpiKIQCkCaT1I4NLCF77If\/vb32zixInWoEEDdyYZe7pYTBG+mmS+xO+++67hGLbDSgn7Cen5Zj6nYKT497\/\/3TDKjb1MHMPYwSiZSiECmSEggcsMx1ClwpcaFuj58mYBSjKbiqGqUAYKy1YKVkriGKL8xz\/+YZ06dcpAysFNggVI1NMrIVZV9GPHo6FrFAhI4KLQiinUgdOmn3vuOcPihWcyKoVkIhOFvW6ffPKJ4ThXjWHKyFSugoqwDWLrrbc2HAtrxo0bV0FovRKBcBGQwIWrvTJa2i5duthjjz1m6623nl199dXOeG9GMwhJYq+88oqxiZtz3XDDhw93Z72FpPhpFZP6Xnzxxc6uJQmVZwGFd3IiEDYCEriwtViGy8tquv\/7v\/9zy+EvueQS48s9w1kEOjk2wDMPic1Hem24tm3bBrrMmS4c59vhtthiC+NAVAS\/ankolAgEm4AELtjtk5PScSjmkCFDjC\/5M844w7CEj8tJ5nnOhCOFvvrqK2OPIPNRuDwXKefZb7jhhobzTkvAUHfOC6EMRSALBCRwWYAaxiT5cmPzLwssMO2Fw3p9GOtS1TKPHj3a9Vj5cmexDcN1uKrGj1o4FhvVqVPH6MFNmzYtatVTfQJGIBfFkcDlgnJI8sA6PT24FStWGI6jYWbMmBGS0levmIsXLzaG5YjFXrcdd9yR24J2m2yyiZ177rmOAX8L7kYfIhBiAhK4EDeeii4CIiACIlA+AQlc+WzC\/SaF0sdiMbvnnnusZ8+ezrEA4+CDD7ZPP\/00hdSCHeWcc86x77\/\/3rp27WrnnXdesAubw9Kx0GjjjTd2RgDee++9HOasrEQg8wQkcJlnGuoU2fw7cuRIwx100EHO4vwhhxxiCxYsCHW9\/IXnkFCsdmy66ab20EMPuRWk\/veFfL\/ZZpu5MwRZcIRFl0JmobqHn4AELvxtmPEacPoA7umnn7YOHTrY3LlzjRMIli5dmvG8cp3g\/PnzrW\/fvi7bO+64w21wdg\/6KCHQr18\/o\/1HjRoVyd57SUV1E3kCErjIN3HqFWR1ISsNsewxa9YsO\/TQQy3MJxDQKzn99NONo4K6d+9unBiQOp3oxsReKVtHVq9ebTfffHN0K6qaRZ6ABC7yTZxeBRmy4gSCJk2a2PTp0+2II46wlStXppdonmJjrYQjgzhVYdiwYXkqRTiyvfzyy52FG4Zzv\/zyy3AUWqUMBoEAlUICF6DGCGpRGjduXHICwUsvvWRY\/gibUV6GWfnShjELaThNgXu55ASaNWtmvXr1cscp3XbbbckDyVcEAk5AAhfwBgpK8bbbbjujJ8dG4EcffdTOP\/\/8oBSt0nIgxn369LHly5cbQ29sYq80kgLYP\/\/5T+PYoPvvvz9Si4zUtIVDQAIXurbOX4HbtGljzzzzjDNETC\/ommuuyV9h1uTMVgZ6Z2+\/\/bYx\/PjII4\/Yf\/7zHxs0aJBhneXEE0+03XbbzbDKQk+UhSVroupSCQHmXtns\/9tvv9nQoUMrCa3XIhA8AhK44LVJoEvUuXNne+KJJ9z8zLXXXmv\/\/ve\/0y4vVlO+\/fZbmz17tk2dOtU5zqtj\/gdBwgAyNiPpfR1wwAHWqlUra9SokdWsWdPoUW677ba25557GtsZOM8NYSMOQocJrvfff9+w0sG2B8L7C0zezM3NmzfP7637NQToxXHLkUoszuFeTgTCQkACF5aWClA5+VXP\/jGGry699FK3b4riYcfyu+++M84VQ6g4b45wt956q11xxRXONNbRRx9tHNNDb5DVerVq1XKGfuld7bTTTrbPPvs4561yZEk\/vTF6ECNGjDDmAEmffXm\/\/\/67E66mTZsa59shYMcff7wbPuX4H8SROBgP\/umnn4zyMExJWT1H+RluLZQ9X169q3qF6\/7772\/w44dAVeMpnAgEgYAELgitEMIyMPTXu3dvV\/IHH3zQzdWwd2rLLbd0PSyEihWXp556qmGh\/8YbbzTmcthbN3nyZPvwww+NPWkMfyFyiB2ih\/jhEMKzzjrLCSMCSR4IFEONCBxCiqB6Q5Qc88IQJT02em6IIj05yom4sp9vyZIlxtFArtBrPjAwjFDjTy8St+aVLmsIwI9bTpxI\/IGAv5wIBJWABC6oLROCchUVFbneGEVljxlXTghH5Dh+plu3boYIIjTM1\/EFyXlz7K1DqNhbx+bxX3\/91b7++mtjKBFL9jgsjdx7771G74teFis36dXtvffe1qJFC2MVJAe1kmdVHCd2Ew6xpOfHPY60EGK2PlA+HP5yawnwg6Njx47GDwRtr1jLpfDuwldjCVz42ixQJX755ZcNofrmm28MkWNOi17QO++8Y+XNozHEiVAxl1a3bt2c1Ic8W7dubZSTuT1\/pldeeaUz18U8E46TBvzvdW\/mbbFgTo5es5iIQBgISODC0EoBLmMsFnNDksyhBbiYTsC8L2mGS1etWlVS3F133dWZIsNKC66Q55o4Hum+++5zP1ZKAMVvWMDDUDJDysxZxr30vwgEnoAELjhNpJJkmQAbl3fYYQdnWxM7i\/7svHkm\/FjQ8vPPP3NbUI5hWlaqnn322cbwsL\/yzFNinBo\/hpO5yolA0AlI4ILeQipfxghwUgILXkjw+uuvNzaAc4\/r1KmTW73J4hjmBRO\/4AkTdXfVVVe54WYOf+3Tp0+p6j722GPGwh48L774Yi5yIhB4AhK4wDeRCphJAhhY3mabbdxWBuYI\/WnTi8Phh3kq5hO5D4VLo5DTpk0zHHsaWbjDQiCGI70kmZP0RI2VrT169PBe6SoCgSYggQt086hwmSZQo0YN876s\/\/Wvf5VKnsNdcW3btnWHobKHr1SACD4w50hvDcfpAcxTtmvXrlRNORCW3hsLg1iEU+qlHkQgwAQkcAFuHBUtOwTohTRs2NDYO8fG8cRcBgwY4LwGDx5s\/i0FzjNiH2zBmDNnjuF22WUXY0Wpv4qYPsNyDad8sy2EuTj\/e91HgkBkKyGBi2zTqmLlEWCvHnvzeJ\/Yi8PvqKOOMqyqsJgCw9L4RdFNnDjR2NeGyTMc2yfYrO\/Vle0ebITnGaswmETjXk4EwkJAAheWllI5M0qAYTfsUk6aNMlef\/31UmnHYjFnfQVPthT4F6PgFwW3bNkyZ2KNvYvXXXed4dgn6NUNfw6HZcENG\/axSOO901UEwkJAApeDllIWwSOA8WVEjpIxFMnV7zDazBFBn3zyiWFezP8uCvfnnnuusx6DCbNLLrnEcP56sRdu\/PjxVr9+fWdizf9O9yIQFgISuLC0lMqZcQIsNmFuaezYsfbee++VSp8tBd6XPlsK6NGUChDiB448Yuh1o402sqKiIqOuOK9KX3zxhV122WXukU3vzFe6B32IQMgISOBC1mAqbuYIbLbZZnbGGWe4BG+66SZ39X8wLMexPNjIpDfjf5e7+8zmtHDhQmMjN6myFWL77bfntsQxHIvdTza6czIDm+NLXupGBEJGQAIXsgZTcTNLgI3fLDrBuDPDkTgvBxZeeL045qg8\/zBfTzvtNEPkOFfvzDPPLFMVjFG\/+uqr7rw9TmUoE0AeIhAiAhK4EDWWipp5Apx8gHkqei704nD+XOjtMA\/15ptvGl\/8\/ndhu3\/ggQeM4VgW13A8UCwWK1UFjiHi1IdYLObm3erVq1fqvR7CR6DQSyyBK\/S\/ANXfOEoHCx4jR4403Lx580qoME\/lLZVPtqWgJGDAb6gTe94oJpu1t9pqK26dw\/A0DisvGFNmn+Chhx7q3ulDBMJMQAIX5tZT2TNCoFmzZvb3v\/\/dOEAVx9yUP+GLLrrIMDT84osv2ttvv+1\/FYp7eqfMq3Eq95FHHmnHHXdcqXIPHDjQBsYdRxw1bdrUbr755lLv9SACYSUggUun5RQ3MgQ45wwrHTiG8hYsWFBSN8SNoUo8wtiLGzJkiE2ePNm22GKLMqcEvPvuu07QEDXqjnmy2rVrU1U5EQg9AQlc6JtQFcgEgRYtWhhGhHEM0yEK\/nTZUoAB4ueee85Z3Pe\/C\/L9xx9\/XGJ+i3k3RM4rL\/VkWJJeK65fv3627777eq91FYHQE5DAhb4JVYGQElCxRUAEskxAApdlwEo+PAQ4Dw0Xi8WMDc5LliwpKXyDBg1KTFsls3xSEjBAN97CEY79wewWJrf8xWMz9+zZs61ly5bODRo0yP9a9yIQegISuNA3oSqQKQK77rqr4dgjxjEyiJw\/bQQBY8Qc\/on1ff+7IN5jgYUTE5o0aWKJC2deeeUVu\/POO43Vo5z\/hmM\/YBDroTIlISCvKhGQwFUJkwIVEoErrrjCVRcL+lj0cA\/xD5bWY6OSc9PYEB33Cuz\/M2bMMBbEeAtHsL3pFfbHH380rLRgfmzgwIHG+Xc4772uIhAVAhK4qLSk6pExAiy04HBPLOljdNifMKstsdvIasOvvvrK\/yow9ytXrjQ2r7NwpG\/fvta5c+dSZWPbw5dffmm77757ic3JUgH0IAIRISCBS9qQ8ix0ApdffrlDwNAec1juIf7BmWhHH3202zOXuNIy\/joQnq79uQAACo5JREFU\/9MDnTVrljVv3twYpvQXavTo0TZ8+HBjOJJrjRo1\/K91LwKRIiCBi1RzqjKZIoAlD3o43333nRUVFZVKFgGJxWJG727RokWl3uX7gbPtGFr15tbY2uCVafHixYaVEp7Z99aqVStu5UQgsgQkcJFtWlUsXQIDBgxwSbBqkuE+9xD\/2Hnnne2www6zX3\/91RCTuFep\/\/P1wMKYPn36GHOEDKXuueeepYrCGXAIdteuXe38888v9U4PIhBFAhK4KLaq6pQRAkcddZTRy2GujfPT\/IleeeWV7hGL+8uWLXP3+f5gvu2zzz5zK0EROH95RowYYaNGjXImxx588EGLxUobWvaH1b0IRIWABC4qLal6ZJwAKxA5ToeEb7zxRsOmI\/e4du3aGb0lTh\/wDwPyLh8OO5lYKuGIn4cfftj8c2vz5883FpZQLnqc22yzDbdygSSgQmWSgAQukzSVVuQIcOhn06ZNDZNXzzzzTKn6sZISG5WISqkXOX6gB8k5byz7Z2vATjvtVFIC\/M444wz74YcfrHv37oZprpKXuhGBiBOQwEW8gVW99AjQE8JGI6mwIhHB4D5Ijt4bc2udOnUyhin9ZeNonPHjxxtn2rEoxv9O9yIQdQKFJnBRb0\/VLwsE6B01atTIZs6caYhFFrJIK8levXrZlClTrKioyBhW9RKbO3eueQtlELqGDRt6r3QVgYIgIIEriGZWJdMhwBCkt7yeIct00spW3Pbt2xtDqV76zBf26dPHli9fbr1797aePXt6r3QVgYIhIIErmKZWRdMhgMDFYjHDzBXnpbHI5JxzznFH0bDhm1WKzz\/\/vE2fPt3oOf3000\/pZJd2XBa\/0Ktr3LhxoLYypF0xJSAC1SAggasGLAUtXAKcJnDsscc6APSKMGJ877332g033GCcFYdpLPbG0ZPC2gmHpMZiMatXr57baoDpr8MPP9yZ0GJF48CBA23YsGE2ZswYmzp1qmHVH\/ftt9+WWq3pMqzmB+lce+21bivA\/fffb3Xr1q1mCgouAtEgIIGLRjuqFjkgwP6xCRMm2O2332733HOPMa913XXXuSX4J554oh1yyCHG5uomTZoYvTyKxOrFjz76yLAwMnbsWKOnN3ToUONoGnqFrGzcZ599jJWPOHpcbDtgzq9169bWpUsXO+aYY4zeIkf5+HuLiCy9Rb9BaDZ7d+jQwTjMlI3dlIlyyOWdgAqQBwISuDxAV5bhJID9xoMOOsitVGR7AKLDhm+\/6DBE+cUXXxhDlBg9Zg\/aBx98YJMmTXIbrZOJ4h577GGIIg5h\/P33323BggWGPcnJkyfbU089ZfQWWcXp7y0yTEpvkZMCmCdEGOk5kjerPwkfTtIqtQhkhoAELjMclYoIlCHA2XFeT6xz584lPbFEUaQnhijiECe2InCSAQLHPJpnIBkh7d+\/v1s0wuGlHTt2dAeVbrnlls74M702zHTFYjHDwkqdOnXKlEkeIlBIBCIjcIXUaKpr9Akwb4aZsMS5O+xiYqnEP3fHvB0nHnAGHL29N954o8SocvRJqYYiUD4BCVz5bPRGBEJDgCHKXXbZxbCfydBlaAqugopAFglI4LIIV0mHhYDKKQIiEEUCErgotqrqJAIiIAIiYBI4\/RGIgAiIQBoEFDW4BCRwwW0blUwEREAERCANAhK4NOApqgiIgAiIQHAJBF\/ggstOJRMBERABEQgwAQlcgBtHRRMBERABEUidgAQudXaKGXwCKqEIiEABE5DAFXDjq+oiIAIiEGUCErgot67qJgIikDoBxQw9AQlc6JtQFRABERABEUhGQAKXjIr8REAEREAEQk8gjwIXenaqgAiIgAiIQIAJSOAC3DgqmgiIgAiIQOoEJHCps1PMPBJQ1iIgAiJQGQEJXGWE9F4EREAERCCUBCRwoWw2FVoERCB1AopZKAQkcIXS0qqnCIiACBQYAQlcgTW4qisCIiAChUIgGwJXKOxUTxEQAREQgQATkMAFuHFUNBEQAREQgdQJSOBSZ6eY2SCgNEVABEQgQwQkcBkCqWREQAREQASCRUACF6z2UGlEQARSJ6CYIlCKgASuFA49iIAIiIAIRIWABC4qLal6iIAIiIAIlCJQLYErFVMPIiACIiACIhBgAhK4ADeOiiYCIiACIpA6AQlc6uwUs1oEFFgEREAEcktAApdb3spNBERABEQgRwQkcDkCrWxEQARSJ6CYIpAKAQlcKtQURwREQAREIPAEJHCBbyIVUAREQAREIBUCxQKXSkzFEQEREAEREIEAE5DABbhxVDQREAEREIHUCUjgUmenmMUE9CkCIiACgSQggQtks6hQIiACIiAC6RKQwKVLUPFFQARSJ6CYIpBFAhK4LMJV0iIgAiIgAvkjIIHLH3vlLAIiIAIikDqBSmNK4CpFpAAiIAIiIAJhJCCBC2OrqcwiIAIiIAKVEpDAVYqocAOo5iIgAiIQZgISuDC3nsouAiIgAiJQLgEJXLlo9EIERCB1AoopAvknIIHLfxuoBCIgAiIgAlkgIIHLAlQlKQIiIAIikDqBTMWUwGWKpNIRAREQAREIFAEJXKCaQ4URAREQARHIFAEJXKZIhikdlVUEREAECoCABK4AGllVFAEREIFCJCCBK8RWV51FIHUCiikCoSEggQtNU6mgIiACIiAC1SEggasOLYUVAREQARFInUCOY0rgcgxc2YmACIiACOSGgAQuN5yViwiIgAiIQI4JSOByDDy72Sl1ERABERABj4AEziOhqwiIgAiIQKQISOAi1ZyqjAikTkAxRSBqBCRwUWtR1UcEREAERMARkMA5DPoQAREQARFInUAwY0rggtkuKpUIiIAIiECaBCRwaQJUdBEQAREQgWASkMAFs10SS6VnERABERCBahKQwFUTmIKLgAiIgAiEg4AELhztpFKKQOoEFFMECpSABK5AG17VFgEREIGoE5DARb2FVT8REAERSJ1AqGNK4ELdfCq8CIiACIhAeQQkcOWRkb8IiIAIiECoCUjg8tx8yl4EREAERCA7BCRw2eGqVEVABERABPJMQAKX5wZQ9iKQOgHFFAERqIiABK4iOnonAiIgAiIQWgISuNA2nQouAiIgAqkTKISYErhCaGXVUQREQAQKkIAErgAbXVUWAREQgUIgIIHLVisrXREQAREQgbwSkMDlFb8yFwEREAERyBYBCVy2yCpdEUidgGKKgAhkgIAELgMQlYQIiIAIiEDwCEjggtcmKpEIiIAIpE5AMUsISOBKUOhGBERABEQgSgQkcFFqTdVFBERABESghIAErgRFVW8UTgREQAREIAwEJHBhaCWVUQREQAREoNoEJHDVRqYIIpA6AcUUARHIHQEJXO5YKycREAEREIEcEpDA5RC2shIBERCB1AkoZnUJSOCqS0zhRUAEREAEQkFAAheKZlIhRUAEREAEqktAAreWmO5EQAREQAQiREACF6HGVFVEQAREQATWEpDArWWhOxFInYBiioAIBI6ABC5wTaICiYAIiIAIZIKABC4TFJWGCIiACKROQDGzREAClyWwSlYEREAERCC\/BCRw+eWv3EVABERABLJEoCAELkvslKwIiIAIiECACfw\/AAAA\/\/+uQUZ+AAAABklEQVQDAIEdcvkuEdvfAAAAAElFTkSuQmCC","height":380,"width":440}}
%---
%[output:7d307b14]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]  --- S05 | Section 2: Load the forensic reference database  [Stories L2] ---\n","truncated":false}}
%---
%[output:23aad612]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]  Forensic reference database: data\/list\/forensic_challenge.csv\n","truncated":false}}
%---
%[output:9ebd5919]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    Total entries      : 55\n","truncated":false}}
%---
%[output:568894a2]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    Prescription drugs : 25\n","truncated":false}}
%---
%[output:6f1f305d]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    Everyday chemicals : 30\n","truncated":false}}
%---
%[output:39a4cb8e]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]    Categories (8): analgesic | flavor | food_acid | other | solvent | stimulant | sugar | vitamin\n","truncated":false}}
%---
%[output:4ad7313b]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]  --- S05 | Section 3: Calculate Morgan fingerprints of the reference database  [Stories L2] ---\n","truncated":false}}
%---
%[output:5aa09743]
%   data: {"dataType":"text","outputData":{"text":"[09:42:54][INFO]  Calculating ECFP4 fingerprints of 55 reference entries...\n","truncated":false}}
%---
%[output:67b419e9]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   2% ( 1\/55) FP\r[----------]   4% ( 2\/55) FP\r[#---------]   5% ( 3\/55) FP\r[#---------]   7% ( 4\/55) FP\r[#---------]   9% ( 5\/55) FP\r[#---------]  11% ( 6\/55) FP\r[#---------]  13% ( 7\/55) FP\r[#---------]  15% ( 8\/55) FP\r[##--------]  16% ( 9\/55) FP\r[##--------]  18% (10\/55) FP\r[##--------]  20% (11\/55) FP\r[##--------]  22% (12\/55) FP\r[##--------]  24% (13\/55) FP\r[###-------]  25% (14\/55) FP\r[###-------]  27% (15\/55) FP\r[###-------]  29% (16\/55) FP\r[###-------]  31% (17\/55) FP\r[###-------]  33% (18\/55) FP\r[###-------]  35% (19\/55) FP\r[####------]  36% (20\/55) FP\r[####------]  38% (21\/55) FP\r[####------]  40% (22\/55) FP\r[####------]  42% (23\/55) FP\r[####------]  44% (24\/55) FP\r[#####-----]  45% (25\/55) FP\r[#####-----]  47% (26\/55) FP\r[#####-----]  49% (27\/55) FP\r[#####-----]  51% (28\/55) FP\r[#####-----]  53% (29\/55) FP\r[#####-----]  55% (30\/55) FP\r[######----]  56% (31\/55) FP\r[######----]  58% (32\/55) FP\r[######----]  60% (33\/55) FP\r[######----]  62% (34\/55) FP\r[######----]  64% (35\/55) FP\r[#######---]  65% (36\/55) FP\r[#######---]  67% (37\/55) FP\r[#######---]  69% (38\/55) FP\r[#######---]  71% (39\/55) FP\r[#######---]  73% (40\/55) FP\r[#######---]  75% (41\/55) FP\r[########--]  76% (42\/55) FP\r[########--]  78% (43\/55) FP\r[########--]  80% (44\/55) FP\r[########--]  82% (45\/55) FP\r[########--]  84% (46\/55) FP\r[#########-]  85% (47\/55) FP\r[#########-]  87% (48\/55) FP\r[#########-]  89% (49\/55) FP\r[#########-]  91% (50\/55) FP\r[#########-]  93% (51\/55) FP\r[#########-]  95% (52\/55) FP\r[##########]  96% (53\/55) FP\r[##########]  98% (54\/55) FP\r[##########] 100% (55\/55) FP\n","truncated":false}}
%---
%[output:9925eb46]
%   data: {"dataType":"text","outputData":{"text":"[09:43:04][INFO]  Fingerprints ready: 55 \/ 55 entries\n","truncated":false}}
%---
%[output:2e8feb24]
%   data: {"dataType":"text","outputData":{"text":"[09:43:04][INFO]  --- S05 | Section 4: Run the identification search  [Stories L2] ---\n","truncated":false}}
%---
%[output:6c8cc249]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  Identification search complete: 55 candidates ranked in 0.506 seconds\n","truncated":false}}
%---
%[output:54ee5d66]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  --- Top 10 identification candidates ---\n","truncated":false}}
%---
%[output:9081aefe]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  Rank   Name                          Category         Tanimoto  Assessment\n","truncated":false}}
%---
%[output:77a8a1bc]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]     1.  IMIPRAMINE                                       1.0000  *** CONFIRMED MATCH ***\n[09:43:05][INFO]     2.  TRIFLUOPERAZINE                                  0.3273  Low similarity\n[09:43:05][INFO]     3.  NORTRIPTYLINE                                    0.2609  Low similarity\n[09:43:05][INFO]     4.  CYPROHEPTADINE                                   0.2444  Low similarity\n[09:43:05][INFO]     5.  BUSPIRONE                                        0.1695  Low similarity\n[09:43:05][INFO]     6.  nicotine                      stimulant          0.1569  Low similarity\n[09:43:05][INFO]     7.  salicylic acid                analgesic          0.1463  Low similarity\n[09:43:05][INFO]     8.  benzoic acid                  food_acid          0.1316  Low similarity\n[09:43:05][INFO]     9.  benzaldehyde                  flavor             0.1316  Low similarity\n[09:43:05][INFO]    10.  BENZNIDAZOLE                                     0.1311  Low similarity\n","truncated":false}}
%---
%[output:2a3cabb9]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  --- S05 | Section 5: Make a shortlist of suspects  [Stories L2] ---\n","truncated":false}}
%---
%[output:3007f423]
%   data: {"dataType":"text","outputData":{"text":"          Name           Tanimoto    Category    IsDrug    MW_Da      LogP     TPSA_A2    HBD\n    _________________    ________    ________    ______    ______    ______    _______    ___\n\n    \"IMIPRAMINE\"               1        \"\"       true      280.42     3.875      6.48      0 \n    \"TRIFLUOPERAZINE\"    0.32727        \"\"       true      407.51    4.9456      9.72      0 \n    \"NORTRIPTYLINE\"      0.26087        \"\"       true      263.38    3.8264     12.03      1 \n    \"CYPROHEPTADINE\"     0.24444        \"\"       true      287.41    4.6979      3.24      0 \n    \"BUSPIRONE\"          0.16949        \"\"       true      385.51    2.0882     69.64      0 \n\n","truncated":false}}
%---
%[output:006ec365]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  Property comparison: unknown vs top candidate\n","truncated":false}}
%---
%[output:04c9aac3]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]    Property     Unknown   Top hit      Diff\n","truncated":false}}
%---
%[output:0e15c7de]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]    MW (Da)        280.4     280.4       0.0\n","truncated":false}}
%---
%[output:42d8f9f2]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]    LogP            3.88      3.88      0.00\n","truncated":false}}
%---
%[output:423505c7]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]    TPSA (A^2)       6.5       6.5       0.0\n","truncated":false}}
%---
%[output:2a14146f]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  Identification: confirmed fingerprint match (T = 1.000000).\n","truncated":false}}
%---
%[output:5579cf81]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]    The differences in MW and LogP should both be about 0 (same compound).\n","truncated":false}}
%---
%[output:1320730b]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  --- S05 | Section 6: The reveal  [Stories L2] ---\n","truncated":false}}
%---
%[output:047d6fe4]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  =================================================\n","truncated":false}}
%---
%[output:4464470e]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  Forensic identification result -- FC-2026-0004\n","truncated":false}}
%---
%[output:544635fb]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  =================================================\n","truncated":false}}
%---
%[output:77a01a26]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]    Compound name         : IMIPRAMINE\n","truncated":false}}
%---
%[output:185d4111]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]    Tanimoto score        : 1.000000\n","truncated":false}}
%---
%[output:3b6f315e]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]    SMILES (reference DB) : CN(C)CCCN1c2ccccc2CCc2ccccc21\n","truncated":false}}
%---
%[output:940bf875]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]    Prescription drug     : true\n","truncated":false}}
%---
%[output:2363cfb2]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  -------------------------------------------------\n","truncated":false}}
%---
%[output:7e978bcb]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]  Status: a prescription or controlled drug has been confirmed.\n","truncated":false}}
%---
%[output:6a323d9f]
%   data: {"dataType":"text","outputData":{"text":"[09:43:05][INFO]    Possession without a valid prescription may be illegal.\n","truncated":false}}
%---
%[output:2d9d65d9]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAbgAAAF8CAYAAAC9s64RAAAQAElEQVR4AeydCbxV497H\/xtJiEqUuqhMDcoUpUhlJmWq6yLCNU+hq7iGMlyZrnSN8XJS15SxQRGKEpkylItIhkQqIRLh3d\/ntE7r7LPPtM\/ae6+19s+nZ6+1nvWM3+fYv\/1M\/2etP\/WfCIiACIiACMSQwFqm\/0RABERABEQghgQkcDFs1JxVSRmJgAiIQIgJSOBC3DgqmgiIgAiIQOYEJHCZs1NMERCBzAkopghknYAELuuIlYEIiIAIiEA+CEjg8kFdeYqACIiACGROoIoxJXBVBKVgIiACIiAC0SIggYtWe6m0IiACIiACVSQggasiqMIKptqKgAiIQPQJSOCi34aqgQiIgAiIQBoCErg0UOQlAiKQOQHFFIGwEJDAhaUlVA4REAEREIFACUjgAsWpxESgNIEWLVqU9tBT3gioLfKGvhoZBxtUAhcsz1inxheE31VUWcLxnmtljnC48sLxLtURtip+\/jBeHK5+5w\/j3fOee67pHO\/C5CijVx7\/veeXzWuu8yuvLmEpR3nlk3\/uCUjgcs88sjnOmzfPld27lveF4vf3wvqv3Ptdanj\/O+797ykAz+n8vXdcUx1xPD\/icu9d\/e\/wT3WES3WpYdI9ky7x0r0L0i9X+QRZ5qqmRd2qGraycLRFkOlVlp\/e55+ABC7\/bZDLEiivNATi9sVHfdJUU14iUHAEJHAF1+TBVZgv0tRfxDzjH1wu1UuJvCmDPxbP+Pv98nVPWfzOXw6\/P\/feO++eq+fSvSvPzx+He8JxxXGP4x7Hved49jvPn2t5\/rzzHGG454rjHsc9jnsc936HHw4\/7+rd+5\/xw+Hnd\/h5zu+v+8IjIIErvDbPa429Lx7\/1S8+fn\/vPvW998yVMEFUqKK0yMPvMs2PNMjH7\/AjPa5+f+7x4x2Oe\/w8xzP+PPuv3Psd4QiD8\/z9ftzjeI\/jnnBcefa7FqsXzKS+I3x5zh+We5yXJvfE8569q9\/f\/5573nnhvCt+vMNx7\/lz5Rl\/ucIkIIErzHbPW6350kl1\/sL43+HPM9d8Osrgd0GWhXSrkl5Vw6WmlS5eql\/qs5cG4uB3nn91rqlppz57adUkH3+a\/nsvbV0Ll4AErnDbPpCa84XClxOJceWZ+yAcaZGml5Z3z9VzvOOeq+f88XjHs\/euoivhCF9RmEJ6B49Ul436w9yfTzbyUJp5J5CXAkjg8oJdmWZKwP9F6N1nmla6eKTJF266d9X1q0paQeVV3bJlEj6sZa1quQhHm2RSd8WJJgEJXDTbLS+l5guCjL0r9zi+NPDjyrPf4c+zd+W+Oo40M4nrxeOamp+XnndNfZ8ah3CpLjVOVZ5JNzUd\/IjLtbx3vM+1q6g8qe9qWraK0vO\/Ix\/\/s8cLP97JiUAqAQlcKpGIPuei2HyR+J0\/T\/zTPePvd\/4wqfeES\/Xj2fP3rvj5nefvXb135T3j73deeP+V9zxzTed4VxVHXL6IvbA8+53nz9Xvzz1+OP89zzi\/n\/\/e\/y7V3\/+Oe1xqGP8z935HeM\/5\/bn3\/P3XVP+Knnnnd6np8M7z497v\/P7evXclHPe0gXfPs1xhEJDAFUY7q5Z5JKAv1jzCX5212mA1iAK7SOAKrMFVXREoS0A+IhBPAhK4eLaraiUCIiACBU9AAlfwfwICIAIiIAKZEwhzTAlcmFtHZRMBERABEciYgAQuY3SKKAIiIAIiEGYCErgwtw5lkxMBERABEciIgAQuI2yKJAIiIAIiEHYCEriwt5DKJwKZE1BMEShoAhK4gm5+VV4EREAE4ktAAhfftlXNREAERCBzAjGIKYGLQSOqCiIgAiIgAmUJSODKMpGPCIiACIhADAhI4PLWiMpYBERABEQgmwQkcNmkq7RFQAREQATyRkAClzf0ylgEMiegmCIgApUTkMBVzkghREAEREAEIkhAAhfBRlORRUAERCBzAoUTUwJXOG2tmoqACIhAQRGQwBVUc6uyIiACIlA4BCRwwbe1UhQBERABEQgBAQlcCBpBRRABERABEQiegAQueKZKUQQyJ6CYIiACgRGQwAWGUgmJgAiIgAiEiYAELkytobKIgAiIQOYEFDOFgAQuBYgeRUAEREAE4kFAAhePdlQtREAEREAEUghI4FKAVPSodyIgAiIgAtEhIIGLTluppCIgAiIgAtUgIIGrBiwFFYHMCSimCIhArglI4HJNXPmJgAiIgAjkhIAELieYlYkIiIAIZE5AMTMjIIHLjJtiiYAIiIAIhJyABC7kDaTiiYAIiIAIZEZAAgc3OREQAREQgdgRkMDFrklVIREQAREQAQhI4KAgJwKZE1BMERCBkBKQwIW0YVQsERABERCBmhGQwNWMn2KLgAiIQOYEFDOrBCRwWcWrxEVABERABPJFQAKXL\/LKVwREQAREIKsEYi5wWWWnxEVABERABEJMQAIX4sZR0URABERABDInIIHLnJ1ixpyAqicCIhBtAhK4aLefSi8CIiACIlAOAQlcOWDkLQIiIAKZE1DMMBCQwIWhFVQGERABERCBwAlI4AJHqgRFQAREQATCQCCqAhcGdiqDCIiACIhAiAlI4ELcOCqaCIiACIhA5gQkcJmzU8yoElC5RUAECoKABK4gmlmVFAEREIHCIyCBK7w2V41FQAQyJ6CYESIggYtQY6moIiACIiACVScggas6K4UUAREQARGIEIHQCVyE2KmoIiACIiACISYggQtx46hoIiACIiACmROQwGXOTjFDR0AFEgEREIE1BCRwa1joTgREQAREIEYEJHAxakxVRQREIHMCihk\/AhK4+LWpaiQCIiACIpAkIIFLQtA\/ERABERCB+BHIncDFj13kavTSSy\/ZL7\/8Erlyq8AiIAIikAkBCVwm1CIWZ8KECdawYUPbe++9baONNrKLL744YjVQcUVABESg+gQkcNVnFpkYS5YssbPOOst69epl3FPw3377zYYOHWoHHnig\/e9\/\/8MrCk5lFAEREIFqE5DAVRtZ+COsWrXKRowYYS1btrTbb7\/dEomE6729++67duyxx7re3DPPPGPt2rWz0047zRYvXhz+SqmEIiACIlBNAhK4agILe\/DnnnvOdt555xLh2meffeytt96yqVOnWtu2bW306NH20Ucf2bnnnuuqghBuv\/32dsstt9jvv\/\/u\/PQhArEioMoULIG1CrbmMas4otWnTx\/bb7\/9bPbs2bbtttvaI488Yggewuavbv369Z2gvffee26ocunSpda\/f39r3769sRDFH1b3IiACIhBVAhK4qLbc6nIvW7bMBg0a5IYbx4wZYxtuuKFdccUVhnj17t17daj0l5bJIcyJEyfa2LFjrUWLFvb222+7ocxDDz3UcPPnz08fUb4iIAIiEAECAQhcBGoZwyL+8ccfdv\/99xvDi9ddd52xeKRv37728ccf2+DBg6127dqlas28XHlbBBAzFpwMGzbM6tata+PHj3eudevWhnguX768VFp6EAEREIEoEJDARaGVUso4ZcoUN892wgkn2KJFi6xr165ung3Ba9SoUUposxdeeMF23XVXu\/rqq8u88zzWXXddO++88+yDDz4whBKHICKeLZM9PdL+888\/veC6ioAIiEDoCUjgQt9EawpI74x5tu7duxsrIrfYYgsbOXKkIXg77rjjmoCr7wh\/2GGHGQtNCP\/kk08aPbnVr9NemjRp4nqGCNrMmTNtjz32sAULFhhi2rFjR8MvbcQMPRVNBERABLJFQAKXLbIBpvvTTz8Zw44sFmGebYMNNnDzbCwsOf7448vk5IXfYYcd7KmnnjIv\/BtvvGHrrLNOmfDleey222728ssvOxFt3Lixvfbaa9apUycjz2+++aa8aPIXAREQgVAQkMCFohnKFoI5Nhw9qW222caGDBliK1eudMOH9MwQvPXWW69URC\/81ltv7cL\/+uuvFYYvFbmch0Qi4QSNPFm8UqtWLRs1apQxbMnwJWUqJ6q8RSDLBJS8CFRMQAJXMZ+8vGUYsHPnzoZjaPDrr7+23Xff3fWmELzGyd5UasGIQ++K8PSuKgufGr+yZ3qBiKq3OtO\/ehNTYJXF13sREAERyDUBCVyuiVeQ35dfful6S8x7vfrqq4Zr2rSpGyLkHv\/U6P44iNxf\/vKXCsOnxq\/us7e\/bvLkydamTRu3abxHjx5u\/937779f3eQUXgREQASyRqAigctapkq4NIGff\/7ZzbFtt912bvivTp06NnDgQOdY1cicVyKRKBXJi4PgMGToxWG5f7rwpSIH8LDvvvvarFmzjK0FG2+8sdtQvtNOO7mVmD\/88EMAOSgJERABEagZAQlczfjVKDbL7lk00qpVKzdnxrJ8NmfTE8IgMo6N2\/5MUuMwB+aPkxreHzfoe+bj2FrwySefONNfzAEOHz7cmAOU6a+gaSs9ERCB6hKQwFWXWEDhX3\/9ddtzzz2NZf+ff\/6526eGmSzMa2211VZpc0mNg2mtadOmOZNc5cVJm1DAnptssokz\/UX59tprL2e8uX\/\/\/m7ecPr06QHnpuREQAREoGoEJHBV4xRYqK+++soZQmZP2YwZM4x9Z3fddZdbgo\/gpcuIfWgMO3bo0MH8cZhzYyFKujj58MPIMyKN6a9mzZq5zeddunQpEfF8lEl5ioAIFC4BCVyO2n7FihXGsnqW12PBn\/1oWPRnju3UU0+1tdYq3RSExxGHIUzm2dgWwNxceXFyVJVKs8H015w5c4whVlZfesOwrMJkGLbSBBSg0Amo\/hUQ4EfkEUcc4bYNVRBMr5IESn+rJj30L1gCzJk9\/PDD5tl1\/PHHH41Vh4gU81TYfkzNcdy4cS58ahxPNNLFSU0j38\/rr7++WyTDohfMfiHW7OVjIU1RUVG+i6f8RSCSBBgdOeCAA+yJJ54wRn4iWYkcFloCl0PYykoEREAERCDLBHzJS+B8MIK+pSdWr149O\/roo23+\/PnOQPKLL75o+Ddv3rxMdm+++aYxZ9WzZ08Xnji77LKLVRSnTCIh82BfHpvTMfiMvcwvvvjCTjzxRGvQoIFhGzNkxVVxRCC0BEaPHm1HHXWUMcx\/xhln2Nlnnx3asoalYBK4LLbEMcccY+wJY36N+SdWGSJgqVkuXLjQLTxhEQmrIhs2bOj2l7HHDPuP6eKkphH2Z+\/Eg3vvvdfWXntt++677+zII490hpzDXnaVTwTyTeDWW291Bs85Fot5+Ntvv73MvH2+yxjG\/CVwWWwVNmOTPJPC2HHki51nz2Erknk4b+EJQsjCE\/aVsb8MlxrHi5u\/a+Y5Uz96b3PnzrVEImHsm\/v2228zT1AxRaAACLDQ7JxzzjHm82+88Ua3eKsAqh1IFSVwgWBMnwhnrPGGY224+h3DlKyO7N+\/v+vlsfCEBRkI3kYbbeQPGrt7hme9A1lZGRq7CqpCIhAAAQTt\/PPPt0GDBrlRj3vuuccuvPDCAFIunCQkcFlsa5bIk7x35R7HETTMs82bN8\/atWtnzz\/\/faAcNQAAEABJREFUvJuXwwII7wvBMTdJPb0r93LxJ6AaVo0Aozt\/+9vfjGkKfgxiAOKkk06qWmSFKiEggStBEfwNv8BINZEobUeSzdls3L7jjjvcZuju3bsTLJaOnikWVzgRwV\/B8tj4w+heBAqRAFMbvXr1MrYXYXpv\/Pjxxr63QmRR0zpL4GpKMMP4I0eOtNNPP90NPWSYRCSivfvuu8bqUCbHI1FgFVIE8kiAxVf777+\/TZo0yRo1amTM32PYPI9FClHW1S+KBK76zKocQ70UcxPjAEskSvdixQYqciKwhgCjHN26dXPnPmJbFnHD\/N2aELqrLgEJXHWJKbwIiIAIBEzg448\/Ng4sfuedd9w5i8zTY\/Un4GwKLjkJXBabPGK9lKyQKI9Bef5ZKYQSFYEQE5gzx6xPny1t5cpGtttuu9nUqVOtadOmIS5xdIomgYtOW6mkIiACMSMwbZrZnnuazZq1rnXrNsmmTJliGHqIWTXzVh0JXBbRq5eiObgs\/nmFK2mVploEJkwwwx14oNmyZWaHHWZ2zz0bW+qWomolqsBlCEjgyiCRR5AEJPJB0izMtH766adYVfyBB8wOP7zY\/fyz2QknmI0ZY7beerGqZigqI4HLYjPoy718uGJTPhu9WUPg0ksvdYa5N9lkE2fRgxPivb+dNaGic3fbbWZ9+5r99luxGzjQ7L77zNZZJzp1yEJJs5bkWllLWQmXu0S+kNB4X0aJROltAoXEQHXNjAD2W6+55hrDqsfSpUsNm4x77bWXYfEHE1Ysxvj9998zSzwPsa67zowDAP780+z664vd0KFm+l\/DsvafBC5raJVwRQQkfBXR0Tus51999dUOxB577GHPPfecYYic1YWffvqpYcKKPWObbbaZ9enTxziSicOEXYSQfSBoF1xgyR6o2dprm919t9k\/\/lHsQlbU2BVHApfFJg3Ll3gWq1hp0mJQKSIFSCFAT82znn\/DDTfYjBkzbJ999jEMkX\/55Zc2e\/Zso3e36667Gj27MckJrBOSE1mI3X777efCcQRVSrJ5eVy1ygwTkjffbFa7ttnDD5udfHJeilKQmUrgCrLZ819pCV\/+2yBsJeD4JA7y9FvPHzBgQJlitmnTxgYPHmxvvPGGYbCc3hzmrFYl1YSeXv\/+\/Y2DdrGBSjhO6SiTSA48WEDSq5dZUZHZhhuajRtnduSROchYWZQQkMCVoAj+Rl\/i5W8TCJ62UswOgdykyjzbMcccY3feeWeyp1Pbqmo9n6OXzjvvPJs8ebLRuxsxYoRh4JujqrCBOmTIEGvbtq116rTULrnE7LXX+JvMfp2WLTM74ACzp582a9DAkkOsZsnOZfYzVg6lCEjgSuHQQ64ISPxzRTrc+bAFAOe3nj9hwoSMrOdjnPiUU05J9pTG2eLFi+3RRx+1vn37WseOPeyVVxrYtdeadehg1qiR2fHHF\/eo6FWtXBkso0WLzPbe22z6dLMtt7TkEGtxvsHmotSqQkACVxVKGYbRlzi\/lv909BKJhLvqQwQ8Ap7l\/FTr+cy3eWEyvbJh+sjkeCCLT1588UnDYghL8rfbzoxD5EeNMuvZs9jRwzr0ULP77zdbtqziHBHJrbc2u\/XWsuHYAsC79dc3q1fPrGXLYpHbfvuyYQvFJ9\/1lMDluwUKNH+Jf4E2\/OpqYzm\/a9euyd7NDOeyaT2flYuYw2JJ\/ocfms2ebcZ9585muBUrzMaPN7fhumFDc6azbrnF7IsvVhfWd1m61JLzfmaI5fz5vhfJ2+++K35Xp47Z2LHmRHWLLZIv9C9vBCRwWUSvL3H14LL45xXZpFnmz342zgps1aqV4djAnSvr+W3aFAsUQ4i4+fPN7rrLknN35pbxv\/yyWf\/+xcOLhB082OzNN\/lbLkZev75ZkyZmLP0v9in7ufHGZohl2TfyySUBCVwuaQedV4TTk\/hHuPFqUHSW+O+Z7E5xPAyW8znzDMeqxxokW6OozJOdeqol5+7MFi40Y\/jyqKOKVz6+\/77ZkCFm7dubTZxYnA1WR+gBPvFEcZxiX32GkYAELoutoi9xfvVqDi6Lf2KRSnrmzJm2995721dffWXdu3e3559\/PtnLaehcWCrCfNxxxxXbhmSujqHLU04xa97crGvXNaVMTu9Zt25m55xjFjNTmWsqGYM7CVwMGjGKVZD4573VcloAVkZieYSN2YcddpjxXLdu3ZyWobqZYfz4kEPMRowonltj8Yg\/DRaaJLXarrzS76v7MBGQwGWxNfQlrh5cFv+8IpP0Aw88YIcffritWLHC+vXrZ1geWQ\/1iEwN0he0dWuz\/v3NsFLyv\/+lDyPf\/BKQwOWXf8HmLvEvjKa\/7bbb3F603377zQYOHGj33nuvrcMkVkyqf\/nlZo0bV7zgJCZVLV2NiDxJ4LLYUPoSVw+uqn9eF110keG22WYbw+zURG9FQ1UTCGE4bEqeffbZ7lSN66+\/3oYOHWqJRCKEJc28SJjgogc3aZLZs89mno5iZoeABC47XJWqCIiACIhAnglI4PLcAOmzj7+verdr2vjmZBfgxhtvNNwnn3ziVhcefPDB5tlZxIAwQ3xrYoT7jra94IILbNCgQbb22mvb3Xffbf\/gfJhwFzvj0rGiMtlcbmN3xokoYlYISOCygrU4Uf5H5y6RiNewDHWqqhODikkxjIcYeKEwU9WyZUvj6Jf58+fb8OHDjSNgmjRpYieeeKI9+eST9jNm6r0IIbti0f+kk04yRLt27dr28MMP28kFcD4Mlk9isG4mZH9NNS+OBK7mDMtNQV\/u5aJx8zK8TSQKU\/w5ifr00083r5dzzz33GI7eGse7cJ4Zx8Fw7lnr1q2d8eCioiK3GnGTTTZxosf5aJi8gqPf5ese4e3Zs6dRzg2Tk1Pjxo0z7EHmqzzZyJee2mWXlU05OXVqDz1UbAJsLX2rlgWUJx81RZ7AF0q2EvmyLc3RMMcee6zdddddpY6GoefjhV4r+S3JgZ6DBw+2OXPmGEOXnHvWuXNnIz5CyLlnTZs2Ne\/csw8++MCLnvPrsmXL7IADDjAWxzRo0MAoHz3PnBckyxl6m7v92Xz\/vdkzz5hh1mvgQLMC\/c1mYfxPApfFVtGXe\/lwC5WN\/2iYjTfe2J1jdsQRR5QPavWbFi1aGOeeYbPxm2++sZEjR1rv3r2tTp065p17hk3HrbfeuiScx3h1Elm70Ivslvzmp2xbbrmlM57cgXNpspZjuBJmo\/eBB5r997\/hKldmpYlXLAlcvNozdLXxvmQTiUToypbrAnnHw0yaNMk4u2zKlCmG0eHqlqNhw4Z2\/PHHu0NBFy1aZGPHjrVTTz3VzdvNmzfPzduRbuPGjV04hgrp9VU3n6qEZ56wS5cu9vbbb1vL5NwhIrd9gZ0Ps8cexaReeaX4qs\/wEJDAZbEt9OVePtxCY0Mvp2vXrq53E+TRMOuvv74deuihbrgTG4\/Tpk1zG6q33XZbQ\/xGjRplzIsxbEg4zkf7\/vvkmFr5TVPlNwydYjh57ty5bpgUo8lbFOD5MJ06FSND4H7\/vfhen+EgIIHLbTsUXG6FJmTpGjj1eBh6Odk4GoYl+QgOG6o\/+ugjw3I\/98zbsQBk\/PjxdsIJJxiLVAjHIpUvv\/wyXZEr9Xvttdec4eQFCxYYwo3h5E033bTSeHEM0KSJWbNmZj\/8YMbpA3GsY1TrJIHLYstV9OU+YMAA4xdvFrMPddIVsQl1watZOEQGMfEfD5Oro2HatGnjenMIKiLLopYePXoYC1hefvll69+\/v9HjIhyOBS3M51VWRcSM7QxLliyxXr16uYUlG220UWXRYv3e68XNmBHrakauchK4PDTZs88+azfddJPxy\/foo4+2zz\/\/PA+lyE2WHGrJCsANNtggNxmGKJfyjofJuIg1iMiwKPN0zMcxXPrII484G5FY9H8\/2e3ADRkyxA01egtaWAnJvjZ\/thhOPuigg2z58uVufu\/RRx+19bQBzDQP5\/8rCc+9BC6LbeH1UlKzQNiGDRtm7BViIyyT8+yH4ksjNWzUn5s1a2Z8YdJr8NfFY5NIJPzesbl\/+unf7KijzjCOh+nTp4\/r5SAmYagg83GswGQ+jnm6yZMnu9Wc5557rm2++eZGb8\/bYN64cWO3946\/T1Z7HnfccYZVFcIWFRXFynByTdrGEzj14GpCMfi4ErjgmZZJMfVX8LrrruuWcrNvqW\/fvvbLL78YFi0QOr50vC\/\/MgnF0OOPP\/6IXa1GjzY77LBaVrfudDvnnIFGr4c2D2NF6X1h3BnHnNwXX3xhLFRhCB3DzwxDYj2Fv88nnnjCbdDHogphE4l4\/jjJpJ123NGSP1jNPv7YbNGiTFLIepyCzEACl4Nmr1evnrE0PDUrzC8haAxl7ZH8CciEPYsAOnbsaPjhUuNE\/ZlFDSxxZ0EEe7j4EqV38Nlnn0W9aq78t91mdsIJluzlmPXsub7dcstQZ4\/RvYzAB+3CnOENN9xgc+fOdQtV6LkxxEwvHHHjyJsIVCWnReQEoN124\/QMM1ZT5jRzZVYuAQlcuWhq\/uJf\/\/qXG8JhBRvGc4855hjjCz415d2S\/2cw6T9y5EhjSIgVap2Ss9Y4xICNvalxovbMBudLL73UWD3I0nXKz0ZnRJ3eAULHggVW+uEwZUWYKLnrrjM7++ziL7nrry822xT1Tg6LTx577DE354a1Eolb+X+Ryf9l3UsJnMMQig8JXEDNkC6Ziy++2JjQ\/+c\/\/2n8An7wwQeNTbD0WFLn2xKJhJu0Z7Ud9gdr1aplOMSAoUtEYOXKlemyCbUfw61jxowx7Clec801bjiW+R\/sLSJuzP8wTEtd2bDMXi0cq\/vgxHxQqCuYLNyff5pdcIHZoEGW7K2Z3X23WRyN54dlDjGJPJT\/koMwrlwSOIchFB8SuCw3A3uOrr76avPm21asWOHm2zCrxPAkAuAvAkLIcu333nvPcIgBv5z5sm\/Xrp1NmDDBHzzU96+\/\/rox3MUiC1aKYjORrRGs4GNVH0NezP3AAbFjGXvbtm0Nh7FhRJ2eHTYNEUkWN4StwqtWmZ10ktnNN5vVrm328MNmBWA8P2zNEIry0INbK\/mNmvyzt19\/DUWRCr4QyeYoeAY5AYBRXL7IX331VWOOjaFK5tuw4ffOO++UKQOWKHCIAb0chorYvMs+Jr7wWdZdJlJIPBCr0047zdVzxowZxlwj4sWcIoKXrpj169d35qbYVoDDkj7L2tdbbz1nuBeRpFeHPUYsaKRLI9d+nFrTs6dZUVHxAoNx48w4G6z65VCMOBBI\/gknR2jMkr9h7e2341Cj6NdBApfjNtx9993Nm2\/DHuGLL75ou+yyixueZMl2uuLQy5k1a5YNGzbMmLdif9JOO+3kVmIGZXYpXb7V9fP3TkeMGOHmH1lOTu8VsaLHVtU0saSPKPJDgBV7O+ywgzEXyfJ1enjdu3c3hnxXrkx2oaqaaIDhli0zO+AAs4kTzRo0sKQIm0ZOoyQAABAASURBVO23X4AZKKlIEqAXR8GTv+u4yOWZgAQuDw3AFz2LR\/zzbcy1MT\/HsFw6w7jMUdF7YdM0osHyer7ssR6PAOR7UQYbiJlnYyj1xx9\/NHqaCBtlq8ncDT076stwrderYxgXQ8UDBgy0pk0TluwsWppOcNZa9uuvzbp1M5s+3WzLLc34Misg4\/lZ4xqHhPMxDxcHbtmqgwQuW2SrkC4bvZlvY0gOQfDPtT399NOGS02GOT1Eg\/ktLMazT6l\/\/\/5GzxCTTKnhs\/381ltvGdbkMeg7f\/5823nnnY1eKYLXvHnzQLP3enUMgd5xxx1JkRliS5asbcnOoiU7tMn5PrORI80YOgw0Y19iySom62v29ttmLVsWi1yBGc\/30dBtKoFOnf5MDlO+bb\/8cm\/qKz3ngYAELg\/QU7Nk6TyCwFwbvaAPP\/zQDjnkEOdYUUivLTUOQsKCDVYeNmvWzDyhYa4qF3vKWATCPBvCysZghJchVIQXwUstb5DP2D08\/fTTbfToE23OHDMOmWSY8OWXzfr1M9t8c3O9uqT2Bpmty2vPPc3mzjVr397spZfMCtB4fqBM45YYP3q+\/XYfGzv25Fib4ItKu0ngKmupHL5nro1ztRAK5tpw7AljxSXDkz9grjylPAggiy6wGs\/QHasNEUl6hlhISQle40eGT+lBtkz+n8w8G8OtDCEiwpSRjcI1zqQaCbRuXbzfbMECs0ceMdt3X7PkCKnr1e26qzkhuuUWs6VL0ye6eLG5sMylpQsBcnqIiFqyo2zks88+ZlOmmBWo8fx0mOS3mkAikXCLq3hkgRVXufwRkMDlj33anP1zbYgG4uHNt3miwrM\/MmeCDUx2Y9hbxp4yFnsMGTLEbapm5aY\/bE3u6WUitgyJIrYMq5IngocY1yTtmsZdbz2z3r3NJk82d2RJEocToDffNEOYmjY169OneDGIP68vvjDX22M15LvvmuH87xFA5vjY2\/TAA8X73dipseGG\/lC6F4E1BLBKxNMr\/NFwI5c3AhK4vKGvOGOG\/HCIB5ZNWF7vHxZM9+uQY1gQNBZg7LjjjoZdQbYisOKQeb6Kcyz\/LSJ24IEHGvNsnBiN0DI\/iOCxyKX8mPl5k+xc2tChlqy\/lfTq2CM\/Zoy5lY6tWplhdQTx8kpYp06xFRLPEonn77\/SY7vppuL9bn7\/Cu71qgAJYIGIakvgoJBfJ4HLL\/8q5c42Aubb2BPHBmnO7ELwmG9jA3VqInvvvbcRhoUYDRs2TA6nTTEWaGBANzVsRc8sYGHYkWX5zzzzjGGFnuFTVjRyZEpFccPwjo3XXq8uOa1pF11k1qiR2QcfmGF15O9\/X1PKCy8sXjDCysiiojX+uhOB6hLo0KGD2yLDdANm+qobX+GDIyCBC45lVlNKJBLJIbjeyeG39w1TXrWT394VzbcxF8ZCDAzmMnzJXBmbpisrJNZC6DXi6J2xFYG47GNj8QuCtw6WZStLKGTvt922uNfGkOSjjxbvYfNbHGF599\/+ZobDzNa334asAipOZAgwF47VIf5fYtFVxgVXxBoTkMDVGGFuE2C+jQUkWDVhvg0jxsy3sREawUstTb169ZLDdUONjeKD6LakBvA9s4Gc1ZnMseHYRM7CF+Ky6ZreoC94JG9r1TJnbWTSJLNDDy1dBQwk4xjOZA6v9Fs9iUDVCXjDlOmmEqqeikLWlIAErqYE8xQfs1XefBu\/FlmQwpDlPvvs42xYphaLlZXsu0v155meGdsSMAHGiky2LeCYY2PrAmbCCBd3x0IU3BVXmBUVFQ9Zxr3Oql92CGihSXa4VjfVAha46qIKZ\/iuXbu63hlH7Wy66ab2wgsvONNf7FFb7F9Fkab43333XXIuapAhkCwawWoI2w2YY8OxSjJNtNh7seqyXTuzc84x+\/332FdXFcwCAU\/g6MGlGlTPQnZKshwCErhywETJmzkyTH\/RE2NbAWVnjxqmv5hLSzXjtWrVKvPeYxqMZ4Y7Ma3FfN26665rONIpRMcU4\/Dh5sx\/YRmlEBmozjUjgBUfDKyzUIt58JqlptiZEpDAZUpO8QqagCovAiIQfgISuPC3UZVLyBAjPbbZs2cby\/iXLl1qLBbxlvmT0PPPP18yhPntt98ae+RYRMJ83mabbUYQuSSBLl3M+vY1d85b8lH\/RKDaBDgWi0gMU3KVyz0BCVzumWc9R4YmmVN77LHHjKESb6N2ixYtjFWRzK9x1txTTz1lCB5zcKb\/yhC44QZt6i4DRR5VJuDNw5Xd8F3lJBSwhgQkcDUEGOboRxxxhDGvNmzYMPP2wNWpU8fto0PksEwS5vLnomy1a5sldd\/WX79sbnRosXjC+7p1y76XjwhUREBbBSqik5t3ErjccM5bLiwWYXM2lk8+\/fRTu+2224x9dGwUz1uhQpQxxpo\/+cTcUTvpinXKKWYffWR2+OHp3spPBMongAUifliy9YYVy+WH1JtsEYijwGWLVaTT\/eyzz1z5Od7G3eijUgK3327WrJnZQw9VGlQBRKAMAX5EInJsE5g5c2aZ9\/LIPgEJXPYZ5z0Hjrih94b5Lsxv5b1AESnAqlVm\/C4YOzYiBVYxQ0eAvaSHJ7v\/nGEYusIVQIEkcAXQyFg5Ya9bs2bNSubiCqDamVXRF6tXr+KHp582w3xX8ZM+RaDqBC6++GJ7\/PHHzZuPq3pMhQyCgAQuCIohT4MN4BSR1ZVc5apGYKutzLBosny52YsvVi2OQomACISHgAQuPG2RtZJI4DJHy0GoxNYwJRTkKiGg1yEjIIELWYNkozgSuMypegL35JNmf\/6ZeTqKKQIikHsCErjcM895jhK4zJG3b2\/2l7+YLVhg9vbbmaejmCIgArknECmByz2eeOQogcu8HRMJsx49iuM\/9VTxVZ8iIALRICCBi0Y7ZVxK7FFi0bxu3brWuHHjjNMp5IjewajjxhUyBdVdBKJHQAIXvTarVomxQ0mEli1bWiKR4LZAXebV3mcfs+TvA3vrLbP58zNPRzFFQARyS0ACl1veOc9Nw5M1R469yv33L05nwoTiqz5FQATCT0ACF\/42qlEJJXA1wlcS2VtNqe0CJUgK6kaVjSYBCVw0263KpZbAVRlVhQFZaLLOOmZTppgtW1ZhUL0UAREICQEJXEgaIlvFkMAFQ7ZBA7NOncx++83s2WeDSVOpiIAIZJdAOAQuu3Us2NSxPzlv3jxba621bJtttilYDkFVXMOUQZFUOiKQGwISuNxwzksunCDASQJbbLGFrZ\/uRM+8lCq6mSJwDRr8YYsX\/8\/48RDdmqjkIlAYBCRwMW7nAhmezFkLbrutWZMmO9szz7S2adOm5SxfZSQCIpAZAQlcZtwiEcsTOPbARaLAEShkjx4Hu1KO1XJKx0EfIhBmAhK4MLdODcvmCZyOyakhSF\/0Q1ebNXnyySd9vrqNLAEVPNYEJHAxbt4PPvjA1U4C5zAE8tGxY0dn8mz+\/Pk2e\/bsQNJUIiIgAtkhIIHLDtdQpKoeXPDNwIrUQw45xCX8lKwvOw76EIGwEsiywIW12vEv17Jly2zRokW2wQYbWNOmTeNf4RzW0BumHCfryzmkrqxEoPoEJHDVZxaJGF7vbbvttpOR5YBbbP\/993fbLl577TVbwEFxAaev5ERABIIhIIELhmPoUvEELsrzb6GDurpAderUsX333df+\/PNPmyDry6up6CIC4SMggQtfmwRSIglcIBjLTUTDlOWi0QsRCA0BCVxomiLYgkjgguWZmlrPnj2dCbTJkyfbjz\/+mPpaz3knoAKIgJkETn8FIiACIiACsSQggYtls5qpB5fdht1ss82sQ4cOtnLlSnvuueeym5lSFwERyIhApgKXUWaKlBsCf\/zxh3388cdu9SSrKHOTa+Hlonm4wmtz1ThaBCRw0WqvKpV2\/vz59ssvv7j9bxtuuGGV4ihQ9Qn06tXLRcIu5e+\/\/+7u9SECIhAeAhK48LRFYCUJ\/fBkYDXNb0KtW7e2bbfd1pYsWWKvvPJKfguj3EVABMoQkMCVQRJ9Dwlc7trwoIMOcpmde+65dtlll9mwYcNs1KhRNnHiRGMjOGfyaZWlQ6QPEcg5AQlczpFnP0MJXPYZeznQe9t0001t1qxZdvXVV9v5559vxx9\/vB188MFuEUqLFi1so402cvOhDRo0sDZt2tiee+5pzN8R7rzzzrPBgwfbiBEjnMP81\/Tp023OnDn21VdfGfOpXl66OgL6EIEqE5DAVRlVdAJK4HLTVgjRgw8+aN99951ddNFFduWVVxqCddxxx9mBBx5ou+22m2211VbmzYMS7v3337eXX37Zxo8f73p6w4cPtyFDhthpp53mHPvr9tprL9thhx3cHCpWU7Al2q5dO+vWrZv17t3bzjzzTNdbvOWWW2z06NElvcX5yblX9RZz0\/bKJRoEJHDRaKdqlVICVy1cGQVevny59evXz\/WwLr\/8crvuuuuc6KQOUXqiw6If7Fa+88479sILL9jDDz9st912W4koHnvssYZDGNu3b18ijL\/++qvryb333ns2depUe\/TRR+2OO+5wvcX+\/ftb3759S3qLzZs3d73F2rVrO3FEFBHKLbbYwgnu3LlzM6qrIolAVAmUEbioVkTlLibAL\/iFCxfaeuutZ3yxFfvqM2gCzLl98skntssuu9igQYMqTR7RadKkiSE69MT69OlT0hNDFOmJ4Zi7e\/31180TRuxdLl261J09N23aNGPF5siRI404AwcOdALXo0cP69y5s7HoZfPNN7fffvutRBQZ6vzyyy\/tmWeeMW++sNLCKoAIxISABC4mDelVgy9HvhRZ3bf22mt73roGSIB5svvuu8\/9iLj\/\/vutVq1aAaZeNqn69eunnbsbOnSokT\/lYbgUMWPebsWKFYao0VtEDE844QSXKILMwhf3oA8RKAACEriYNfJjjz3marRs2TJ3ze1H\/HNbvHixnXrqqa6iCAyLRtzD6g\/es4ry6aeftpkzZxqi8sMPP6x+m5sLvUVv3o6FLEVFRW5hC7nfe++9XOREoCAISOBi1sz8gqdK2ngMheAdCzy+\/vprJxjnnHNOmQzeffddt4rykEMOsY4dO9o222xjG2+8cd5XUdLjpEeP2DEXWKbg8hCBGBKQwMWsUQ877DBXI4SOFX3uQR+BEPjvf\/9rY8aMcasii5K9orXWKvu\/D8OJrKJkvmv33Xc3Fn7UrVvX5Z\/JKkrmUpm7a9u2rXXt2tWOPPJIO+OMM+zSSy9183D+3uK8efOsvN4iQktcbGf++9\/\/duUJ24fKIwJBEyj7f2jQOSi9nBJgvgVHprfeeqtbrce9XM0I8IOBhSWkwtL+rbfemtsybuedd3bL\/70hSk90EBZ6TvTwpkyZ4oTy9ttvt6uuuqpka0E6YWTBCIuGZs+ebS+++KI9\/vjjduedd9o111xTsufO6y1SJnqL6667rp111lllynbJJZe4nuRdd91l3377bZn38hCrfmSQAAAQAElEQVSBuBGQwMWtRZP1oXfBFyCbhFlGzsq8pLf+ZUiARTt\/\/\/vfjdWMbNA+8cQTq50SouPviR111FFlemLpemPkTb4IXFVXUTI8Tc8vtZA77rij21Lw008\/GSKd+l7PIhBdAulLLoFLzyXyvvxaHzBggFsyzpcpq+wiX6k8VYAeEz8SGjZs6KyN5LoYDHuymCXVAgqLXMpbRYlVlXTlZGgT\/\/\/85z+mhUiQkIszAQlcjFv3+uuvt5NPPtl+\/vlnY68Uy8ZjXN2sVA1bkuw3I3E2Zjdu3JjbUDt6i1hASVdIFr50Tc7lff\/9926oM10Y+YlAXAhI4OLSkmnqkUgkjPkWenB8oWEfkS\/sNEEr8yrI9wzx9uvXz9g8j5URNmfHAQS9e+px8803ux8\/3MuJQBwJSODi2Kq+OrE0nNV\/+++\/v7Nusd9++xnL3H1BdFsOgRtuuMFeeuklY+4sTnNW\/A3ssccetmjRIrvnnnvKqb28RSD6BCRw0W\/DSmvAkBU2DHfddVe38RixY8l6pRELOABGkQcPHuxWHSICnAQQJxwYh6Y+iDj2LnE8Z8UpURHIEwEJXJ7A5zpb9mJNmjTJWrVqZRjuZWk5q+lyXY4o5MfSfLZaYCD59NNPj6UNx169ehl76zDpxepNXBTaRmUUgeoQkMBVh1bEw7IK8NlnnzWOcOEE6qOPPtqtsox4tQIvPj23N954w23S5pSAwDMIQYKJRKLESPS1115ruFWrVoWgZCqCCJQiUKMHCVyN8EUv8l\/+8hebPHmyNWrUyJ1Jxp4uFlNErybBl\/jNN980HMN2WClhPyE93+BzCkeKf\/3rXw2j3NjLxDGMHY6SqRQiEAwBCVwwHCOVCl9qWKDny5sFKOlsKkaqQgEUlq0UrJTEMUT5j3\/8w7p06RJAyuFNggVI1NMrIVZV9GPHo6FrHAhI4OLQihnUgdOmn3rqKcPihWcyKoNkYhOFvW4ffvih4ThXjWHK2FSugoqwDWLLLbc0HAtrJkyYUEFovRKBaBGQwEWrvQItbbdu3eyhhx6yddZZxy6\/\/HJnvDfQDCKS2AsvvGBs4uZcN9zIkSPdWW8RKX6Nikl9zz\/\/fGfXkoTKs4DCOzkRiBoBCVzUWizg8rKa7v\/+7\/\/ccvgLLrjA+HIPOItQJ8cGeOYhsflIrw3Xvn37UJc56MJxvh1us802Mw5ERfCrlodCiUC4CUjgwt0+OSkdh2IOGzbM+JI\/5ZRTDEv4uJxknudMOFLo888\/N\/YIMh+Fy3ORcp79+uuvbzjvtAQMdee8EMpQBLJAQAKXBahRTJIvNzb\/ssAC0144rNdHsS5VLfPYsWNdj5UvdxbbMFyHq2r8uIVjsVG9evWMHtyMGTPiVj3VJ2QEclEcCVwuKEckD6zT04NbsWKF4TgaZtasWREpffWKuXjxYmNYjljsddt+++25LWi30UYb2ZlnnukY8LfgbvQhAhEmIIGLcOOp6CIgAiIgAuUTkMCVzybabzIofSKRsDvuuMN69+7tHAswDjzwQPvoo48ySC3cUc444wz75ptvrHv37nbWWWeFu7A5LB0LjTbccENnBOCtt97KYc7KSgSCJyCBC55ppFNk8+\/o0aMNd8ABBziL8wcddJAtXLgw0vXyF55DQrHasfHGG9t9993nVpD63xfy\/SabbOLOEGTBERZdCpmF6h59AhK46Ldh4DXg9AHc448\/bp06dbJ58+YZJxAsXbo08LxyneCCBQusf\/\/+LttbbrnFbXB2D\/ooITBgwACj\/ceMGRPL3ntJRXUTewISuNg3ceYVZHUhKw2x7DF79mw7+OCDLconENAr+fvf\/24cFdSzZ0\/jxIDM6cQ3JvZK2Try+++\/2\/XXXx\/fiqpmsScggYt9E9esggxZcQJBs2bNbObMmXbYYYfZypUra5ZonmJjrYQjgzhVYcSIEXkqRTSyvfjii52FG4ZzP\/vss2gUWqUMB4EQlUICF6LGCGtRmjZtWnICwXPPPWdY\/oiaUV6GWfnShjELaThNgXu59ARatGhhffr0cccp3XTTTekDyVcEQk5AAhfyBgpL8bbZZhujJ8dG4AcffNDOPvvssBSt0nIgxv369bPly5cbQ29sYq80kgLYP\/\/5T+PYoLvvvjtWi4zUtIVDQAIXubbOX4HbtWtnTzzxhDNETC\/oiiuuyF9hVufMVgZ6Z6+\/\/rox\/PjAAw\/Yf\/7zHxsyZIhhneW4446zXXbZxbDKQk+UhSWro+pSCQHmXtns\/8svv9jw4cMrCa3XIhA+AhK48LVJqEvUtWtXe+SRR9z8zJVXXmn\/\/ve\/a1xerKZ89dVXNmfOHJs+fbpznFfH\/A+ChAFkbEbS+9pvv\/2sTZs21qRJE6tdu7bRo9x6661t9913N7YzcJ4bwkYchA4TXO+8845hpYNtD4T3F5i8mZubP3++31v3qwnQi+OWI5VYnMO9nAhEhYAELiotFaJy8que\/WMMX1144YVu3xTFw47l119\/bZwrhlBx3hzhbrzxRrvkkkucaawjjzzSOKaH3iCr9erUqeMM\/dK72mGHHWyvvfZyzlvlyJJ+emP0IEaNGmXMAZI++\/J+\/fVXJ1zNmzc3zrdDwI455hg3fMrxP4gjcTAe\/MMPPxjlYZiSsnqO8jPcWih7vrx6V\/UK13333dfgxw+BqsZTOBEIAwEJXBhaIYJlYOivb9++ruT33nuvm6th79Tmm2\/uelgIFSsuTzrpJMNC\/7XXXmvM5bC3burUqfbee+8Ze9IY\/kLkEDtED\/HDIYSnnXaaE0YEkjwQKIYaETiEFEH1hig55oUhSnps9NwQRXpylBNxZT\/fkiVLjKOBXKFXf2BgGKHGn14kbvUrXVYTgB+3nDiR+gMBfzkRCCsBCVxYWyYC5SoqKnK9MYrKHjOunBCOyHH8TI8ePQwRRGiYr+MLkvPm2FuHULG3js3jP\/\/8s33xxRfGUCKW7HFYGrnzzjuN3he9LFZu0qvbc889rVWrVsYqSA5qJc+qOE7sJhxiSc+PexxpIcRsfaB8OPzl1hDgB0fnzp2NHwjaXrGGS+HdRa\/GErjotVmoSvz8888bQvXll18aIsecFr2gN954w8qbR2OIE6FiLq1+\/fo5qQ95tm3b1ignc3v+TC+99FJnrot5JhwnDfjf697M22LBnBy9ZjERgSgQkMBFoZVCXMZEIuGGJJlDC3ExnYB5X9IMl65ataqkuDvvvLMzRYaVFlwhzzVxPNJdd93lfqyUAEresICHoWSGlJmzTHrpnwiEnoAELjxNpJJkmQAbl7fbbjtnWxM7i\/7svHkm\/FjQ8uOPP3JbUI5hWlaqnn766cbwsL\/yzFNinBo\/hpO5yolA2AlI4MLeQipfYAQ4KYEFLyR49dVXGxvAucd16dLFrd5kcQzzgqlf8ISJu7vsssvccDOHv\/br169UdR966CFjYQ+e559\/Phc5EQg9AQlc6JtIBQySAAaWt9pqK7eVgTlCf9r04nD4YZ6K+UTuI+FqUMgZM2YYjj2NLNxhIRDDkV6SzEl6osbK1l69enmvdBWBUBOQwIW6eVS4oAnUqlXLvC\/rf\/3rX6WS53BXXPv27d1hqOzhKxUghg\/MOdJbw3F6APOUHTp0KFVTDoSl98bCIBbhlHqpBxEIMQEJXIgbR0XLDgF6IY0bNzb2zrFxPDWXQYMGOa+hQ4eaf0uB84zZB1sw5s6da7iddtrJWFHqryKmz7BcwynfbAthLs7\/XvexIBDbSkjgYtu0qlh5BNirx9483qf24vA74ogjDKsqLKbAsDR+cXSTJ0829rVh8gzH9gk263t1ZbsHG+F5xioMJtG4lxOBqBCQwEWlpVTOQAkw7IZdyilTptjLL79cKu1EIuGsr+DJlgL\/YhT84uCWLVvmTKyxd\/Gqq64yHPsEvbrhz+GwLLhhwz4Wabx3uopAVAhI4HLQUsoifAQwvozIUTKGIrn6HUabOSLoww8\/NMyL+d\/F4f7MM8901mMwYXbBBRcYzl8v9sJNnDjRGjZs6Eys+d\/pXgSiQkACF5WWUjkDJ8BiE+aWxo8fb2+99Vap9NlS4H3ps6WAHk2pABF+4Mgjhl432GADKyoqMuqK86r06aef2kUXXeQe2fTOfKV70IcIRIyABC5iDabiBkdgk002sVNOOcUleN1117mr\/4NhOY7lwUYmvRn\/u9zdB5vTokWLjI3cpMpWiG233ZbbEsdwLHY\/2ejOyQxsji95qRsRiBgBCVzEGkzFDZYAG79ZdIJxZ4YjcV4OLLzwenHMUXn+Ub6efPLJhshxrt6pp55apioYo37xxRfdeXucylAmgDxEIEIEJHARaiwVNXgCnHyAeSp6LvTicP5c6O0wD\/Xqq68aX\/z+d1G7v+eee4zhWBbXcDxQIpEoVQWOIeLUh0Qi4ebdGjRoUOq9HqJHoNBLLIEr9L8A1d84SgcLHqNHjzbc\/PnzS6gwT+UtlU+3paAkYMhvqBN73igmm7W32GILbp3D8DQOKy8YU2af4MEHH+ze6UMEokxAAhfl1lPZAyHQokUL++tf\/2ocoIpjbsqf8HnnnWcYGn722Wft9ddf97+KxD29U+bVOJX78MMPt7\/97W+lyj148GAbnHQccdS8eXO7\/vrrS73XgwhElYAEriYtp7ixIcA5Z1jpwDGUt3DhwpK6IW4MVeIRxV7csGHDbOrUqbbZZpuVOSXgzTffdIKGqFF3zJPVrVuXqsqJQOQJSOAi34SqQBAEWrVqZRgRxjFMhyj402VLAQaIn3rqKWdx3\/8uzPcffPBBifkt5t0QOa+81JNhSXqtuAEDBtjee+\/tvdZVBCJPQAIX+SZUBSJKQMUWARHIMgEJXJYBK\/noEOA8NFwikTA2OC9ZsqSk8I0aNSoxbZXO8klJwBDdeAtHOPYHs1uY3PIXj83cc+bMsdatWzs3ZMgQ\/2vdi0DkCUjgIt+EqkBQBHbeeWfDsUeMY2QQOX\/aCALGiDn8E+v7\/ndhvMcCCycmNGvWzFIXzrzwwgt26623GqtHOf8Nx37AMNZDZUpDQF5VIiCBqxImBSokApdccomrLhb0sejhHpIfLK3HRiXnprEhOukV2n+zZs0yFsR4C0ewvekV9vvvvzestGB+bPDgwcb5dzjvva4iEBcCEri4tKTqERgBFlpwuCeW9DE67E+Y1ZbYbWS14eeff+5\/FZr7lStXGpvXWTjSv39\/69q1a6myse3hs88+s1133bXE5mSpAHoQgZgQkMClbUh5FjqBiy++2CFgaI85LPeQ\/OBMtCOPPNLtmUtdaZl8HYp\/9EBnz55tLVu2NIYp\/YUaO3asjRw50hiO5FqrVi3\/a92LQKwISOBi1ZyqTFAEsORBD+frr7+2oqKiUskiIIlEwujdffvtt6Xe5fuBs+0YWvXm1tja4JVp8eLFhpUSntn31qZNG27lRCC2BCRwsW1aVaymBAYNGuSSYNUkw33uIfmx44472iGHHGI\/\/\/yzISZJNjYk1gAACf1JREFUr1L\/8vXAwph+\/foZc4QMpe6+++6lisIZcAh29+7d7eyzzy71Tg8iEEcCErg4tqrqFAiBI444wujlMNfG+Wn+RC+99FL3iMX9ZcuWuft8fzDf9vHHH7uVoAicvzyjRo2yMWPGOJNj9957ryUSpQ0t+8PqXgTiQkACF5eWVD0CJ8AKRI7TIeFrr73WsOnIPa5Dhw5Gb4nTB\/zDgLzLh8NOJpZKOOLn\/vvvN\/\/c2oIFC4yFJZSLHudWW23FrVwoCahQQRKQwAVJU2nFjgCHfjZv3twwefXEE0+Uqh8rKbFRiaiUepHjB3qQnPPGsn+2Buywww4lJcDvlFNOse+++8569uxpmOYqeakbEYg5AQlczBtY1asZAXpC2GgkFVYkIhjch8nRe2NurUuXLsYwpb9sHI0zceJE40w7FsX43+leBOJOoNAELu7tqfplgQC9oyZNmtjbb79tiEUWsqhRkn369LFp06ZZUVGRMazqJTZv3jzzFsogdI0bN\/Ze6SoCBUFAAlcQzaxK1oQAQ5De8nqGLGuSVrbiduzY0RhK9dJnvrBfv362fPly69u3r\/Xu3dt7pasIFAwBCVzBNLUqWhMCCFwikTDMXHFeGotMzjjjDHcUDRu+WaX49NNP28yZM42e0w8\/\/FCT7Gocl8Uv9OqaNm0aqq0MNa6YEhCBahCQwFUDloIWLgFOEzj66KMdAHpFGDG+88477ZprrjHOisM0Fnvj6Elh7YRDUhOJhDVo0MBtNcD016GHHupMaLGicfDgwTZixAgbN26cTZ8+3bDqj\/vqq69KrdZ0GVbzg3SuvPJKtxXg7rvvtvr161czBQUXgXgQkMDFox1VixwQYP\/YpEmT7Oabb7Y77rjDmNe66qqr3BL84447zg466CBjc3WzZs2MXh5FYvXi+++\/b1gYGT9+vNHTGz58uHE0Db1CVjbutddexspHHD0uth0w59e2bVvr1q2bHXXUUUZvkaN8\/L1FRJbeot8gNJu9O3XqZBxmysZuykQ55PJOQAXIAwEJXB6gK8toEsB+4wEHHOBWKrI9ANFhw7dfdBii\/PTTT40hSoweswft3XfftSlTpriN1ulEcbfddjNEEYcw\/vrrr7Zw4ULDnuTUqVPtscceM3qLrOL09xYZJqW3yEkBzBMijPQcyZvVn4SPJmmVWgSCISCBC4ajUhGBMgQ4O87riXXt2rWkJ5YqivTEEEUc4sRWBE4yQOCYR\/MMJCOkAwcOdItGOLy0c+fO7qDSzTff3Bl\/pteGma5EImFYWKlXr16ZMslDBAqJQGwErpAaTXWNPwHmzTATljp3h11MLJX45+6Yt+PEA86Ao7f3yiuvlBhVjj8p1VAEyicggSufjd6IQGQIMES50047GfYzGbqMTMFVUBHIIgEJXBbhKumoEFA5RUAE4khAAhfHVlWdREAEREAETAKnPwIREAERqAEBRQ0vAQlceNtGJRMBERABEagBAQlcDeApqgiIgAiIQHgJhF\/gwstOJRMBERABEQgxAQlciBtHRRMBERABEcicgAQuc3aKGX4CKqEIiEABE5DAFXDjq+oiIAIiEGcCErg4t67qJgIikDkBxYw8AQlc5JtQFRABERABEUhHQAKXjor8REAEREAEIk8gjwIXeXaqgAiIgAiIQIgJSOBC3DgqmgiIgAiIQOYEJHCZs1PMPBJQ1iIgAiJQGQEJXGWE9F4EREAERCCSBCRwkWw2FVoERCBzAopZKAQkcIXS0qqnCIiACBQYAQlcgTW4qisCIiAChUIgGwJXKOxUTxEQAREQgRATkMCFuHFUNBEQAREQgcwJSOAyZ6eY2SCgNEVABEQgIAISuIBAKhkREAEREIFwEZDAhas9VBoREIHMCSimCJQiIIErhUMPIiACIiACcSEggYtLS6oeIiACIiACpQhUS+BKxdSDCIiACIiACISYgAQuxI2joomACIiACGROQAKXOTvFrBYBBRYBERCB3BKQwOWWt3ITAREQARHIEQEJXI5AKxsREIHMCSimCGRCQAKXCTXFEQEREAERCD0BCVzom0gFFAEREAERyIRAscBlElNxREAEREAERCDEBCRwIW4cFU0EREAERCBzAhK4zNkpZjEBfYqACIhAKAlI4ELZLCqUCIiACIhATQlI4GpKUPFFQAQyJ6CYIpBFAhK4LMJV0iIgAiIgAvkjIIHLH3vlLAIiIAIikDmBSmNK4CpFpAAiIAIiIAJRJCCBi2KrqcwiIAIiIAKVEpDAVYqocAOo5iIgAiIQZQISuCi3nsouAiIgAiJQLgEJXLlo9EIERCBzAoopAvknIIHLfxuoBCIgAiIgAlkgIIHLAlQlKQIiIAIikDmBoGJK4IIiqXREQAREQARCRUACF6rmUGFEQAREQASCIiCBC4pklNJRWUVABESgAAhI4AqgkVVFERABEShEAhK4Qmx11VkEMiegmCIQGQISuMg0lQoqAiIgAiJQHQISuOrQUlgREAEREIHMCeQ4pgQux8CVnQiIgAiIQG4ISOByw1m5iIAIiIAI5JiABC7HwLObnVIXAREQARHwCEjgPBK6ioAIiIAIxIqABC5WzanKiEDmBBRTBOJGQAIXtxZVfURABERABBwBCZzDoA8REAEREIHMCYQzpgQunO2iUomACIiACNSQgASuhgAVXQREQAREIJwEJHDhbJfUUulZBERABESgmgQkcNUEpuAiIAIiIALRICCBi0Y7qZQikDkBxRSBAiUggSvQhle1RUAERCDuBCRwcW9h1U8EREAEMicQ6ZgSuEg3nwovAiIgAiJQHgEJXHlk5C8CIiACIhBpAhK4PDefshcBERABEcgOAQlcdrgqVREQAREQgTwTkMDluQGUvQhkTkAxRUAEKiIggauIjt6JgAiIgAhEloAELrJNp4KLgAiIQOYECiGmBK4QWll1FAEREIECJCCBK8BGV5VFQAREoBAISOCy1cpKVwREQAREIK8EJHB5xa\/MRUAEREAEskVAApctskpXBDInoJgiIAIBEJDABQBRSYiACIiACISPgAQufG2iEomACIhA5gQUs4SABK4EhW5EQAREQATiREACF6fWVF1EQAREQARKCEjgSlBU9UbhREAEREAEokBAAheFVlIZRUAEREAEqk1AAldtZIogApkTUEwREIHcEZDA5Y61chIBERABEcghAQlcDmErKxEQARHInIBiVpeABK66xBReBERABEQgEgQkcJFoJhVSBERABESgugQkcGuI6U4EREAERCBGBCRwMWpMVUUEREAERGANAQncGha6E4HMCSimCIhA6AhI4ELXJCqQCIiACIhAEAQkcEFQVBoiIAIikDkBxcwSAQlclsAqWREQAREQgfwSkMDll79yFwEREAERyBKBghC4LLFTsiIgAiIgAiEm8P8AAAD\/\/4FkINsAAAAGSURBVAMAm0n06pNnlFsAAAAASUVORK5CYII=","height":380,"width":440}}
%---
%[output:1d805ac3]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]  Background (imipramine):\n","truncated":false}}
%---
%[output:2e541b76]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]    Prototype TCA, discovered by Roland Kuhn (Geigy, 1957).\n","truncated":false}}
%---
%[output:360dafe8]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]    Mechanism: inhibits NE and 5-HT reuptake.\n","truncated":false}}
%---
%[output:8f16194a]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]    Therapeutic range: 150-300 ng\/mL; toxic > 1000 ng\/mL.\n","truncated":false}}
%---
%[output:8ea20f83]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]    TCA overdose: QRS widening, seizures, cardiac arrhythmia.\n","truncated":false}}
%---
%[output:2047abc9]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]    Related TCA in the DB: NORTRIPTYLINE (FC032) -- a metabolite of amitriptyline.\n","truncated":false}}
%---
%[output:77be7700]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]  --- S05 | Section 7: Cross-validation with MACCS keys  [Stories L2] ---\n","truncated":false}}
%---
%[output:344e17da]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]  Cross-validating the identification with MACCS keys...\n","truncated":false}}
%---
%[output:0bf29936]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]  Fingerprint cross-validation:\n","truncated":false}}
%---
%[output:4607b3b6]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]    ECFP4 (Morgan r=2, 2048 bits): T = 1.000000\n","truncated":false}}
%---
%[output:00ba5acc]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]    MACCS (166 expert rules)     : T = 1.000000\n","truncated":false}}
%---
%[output:676ccdfd]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]  Cross-validation: both ECFP4 and MACCS confirm identical fingerprints.\n","truncated":false}}
%---
%[output:842d3ca0]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]    Identification confidence: highest.\n","truncated":false}}
%---
%[output:5424e634]
%   data: {"dataType":"text","outputData":{"text":"[09:43:06][INFO]  Running a MACCS identification search over 55 compounds...\n","truncated":false}}
%---
%[output:84f4b489]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   2% ( 1\/55) MACCS\r[----------]   4% ( 2\/55) MACCS\r[#---------]   5% ( 3\/55) MACCS\r[#---------]   7% ( 4\/55) MACCS\r[#---------]   9% ( 5\/55) MACCS\r[#---------]  11% ( 6\/55) MACCS\r[#---------]  13% ( 7\/55) MACCS\r[#---------]  15% ( 8\/55) MACCS\r[##--------]  16% ( 9\/55) MACCS\r[##--------]  18% (10\/55) MACCS\r[##--------]  20% (11\/55) MACCS\r[##--------]  22% (12\/55) MACCS\r[##--------]  24% (13\/55) MACCS\r[###-------]  25% (14\/55) MACCS\r[###-------]  27% (15\/55) MACCS\r[###-------]  29% (16\/55) MACCS\r[###-------]  31% (17\/55) MACCS\r[###-------]  33% (18\/55) MACCS\r[###-------]  35% (19\/55) MACCS\r[####------]  36% (20\/55) MACCS\r[####------]  38% (21\/55) MACCS\r[####------]  40% (22\/55) MACCS\r[####------]  42% (23\/55) MACCS\r[####------]  44% (24\/55) MACCS\r[#####-----]  45% (25\/55) MACCS\r[#####-----]  47% (26\/55) MACCS\r[#####-----]  49% (27\/55) MACCS\r[#####-----]  51% (28\/55) MACCS\r[#####-----]  53% (29\/55) MACCS\r[#####-----]  55% (30\/55) MACCS\r[######----]  56% (31\/55) MACCS\r[######----]  58% (32\/55) MACCS\r[######----]  60% (33\/55) MACCS\r[######----]  62% (34\/55) MACCS\r[######----]  64% (35\/55) MACCS\r[#######---]  65% (36\/55) MACCS\r[#######---]  67% (37\/55) MACCS\r[#######---]  69% (38\/55) MACCS\r[#######---]  71% (39\/55) MACCS\r[#######---]  73% (40\/55) MACCS\r[#######---]  75% (41\/55) MACCS\r[########--]  76% (42\/55) MACCS\r[########--]  78% (43\/55) MACCS\r[########--]  80% (44\/55) MACCS\r[########--]  82% (45\/55) MACCS\r[########--]  84% (46\/55) MACCS\r[#########-]  85% (47\/55) MACCS\r[#########-]  87% (48\/55) MACCS\r[#########-]  89% (49\/55) MACCS\r[#########-]  91% (50\/55) MACCS\r[#########-]  93% (51\/55) MACCS\r[#########-]  95% (52\/55) MACCS\r[##########]  96% (53\/55) MACCS\r[##########]  98% (54\/55) MACCS\r[##########] 100% (55\/55) MACCS\n","truncated":false}}
%---
%[output:9eda134e]
%   data: {"dataType":"text","outputData":{"text":"[09:43:09][INFO]  MACCS top hit: IMIPRAMINE  (T = 1.0000)\n","truncated":false}}
%---
%[output:616264f4]
%   data: {"dataType":"text","outputData":{"text":"[09:43:09][INFO]  Agreement: ECFP4 and MACCS identify the same compound.\n","truncated":false}}
%---
%[output:83798b19]
%   data: {"dataType":"text","outputData":{"text":"[09:43:09][INFO]    Final conclusion: IMIPRAMINE -- confirmed.\n","truncated":false}}
%---
