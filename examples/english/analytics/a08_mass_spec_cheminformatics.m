%[text] # A08: Mass spectrometry x cheminformatics
%[text] EasyMolKit analytics -- layer 3
%[text] Story: a pharmaceutical QC analyst receives a batch of 5 drug samples from a warehouse. The labels were damaged by water and cannot be read. Each sample has already been measured on a laboratory LC-MS instrument and a raw mass spectrum is available. The analyst has to confirm the identity of each sample before releasing the batch.
%[text] The process unfolds in 3 stages of increasing confidence:
%[text] - **Stage 1 -- low-resolution search** (unit-mass tolerance, 0.5 Da): several compounds match, so it is ambiguous (only 1 or 2 in the 200 drugs of this lesson, but more in a larger library).
%[text] - **Stage 2 -- high-resolution exact mass** (5 ppm tolerance): only a few candidates survive. Promising but not conclusive.
%[text] - **Stage 3 -- isotope pattern confirmation:** the characteristic M, M+1 and M+2 fingerprint narrows each unknown down to a single compound with high confidence. \
%[text] **In this lesson you will:**
%[text] 1. Build an exact-mass reference table from 200 FDA-approved drugs with `emk.descriptor.calculate`().
%[text] 2. Simulate 5 realistic ESI-MS (electrospray ionization mass spectrometry; details in Section 2) spectra of 5 selected drugs (Gaussian peak shape, isotope clusters, random noise).
%[text] 3. Detect the peaks of the raw spectra with the Signal Processing Toolbox (smoothdata + findpeaks).
%[text] 4. Search the reference table with a mass tolerance and compare the number of candidates at low and high resolution.
%[text] 5. Calculate the theoretical isotope pattern from the molecular formula (relative intensities of M, M+1 and M+2 from the 13C / 34S / 37Cl abundances).
%[text] 6. Score each candidate by the cosine similarity between its isotope pattern and the observed spectrum and make a final ranked list. \
%[text] Learning goals
%[text] - Explain why exact mass measurement reduces the ambiguity of compound identification
%[text] - Use findpeaks and smoothdata (Signal Processing Toolbox) on spectral data
%[text] - Calculate the ppm mass error and set a suitable search tolerance
%[text] - Derive the M+1 and M+2 isotope intensities from natural element abundances
%[text] - Score candidates by cosine similarity and build a ranked hit list
%[text] - Connect MS compound identification with the fingerprint-based approach of S05 \
%[text] Prerequisites
%[text] - A03 (QSAR regression) completed -- the basics of `emk.descriptor.calculate`()
%[text] - S05 (unknown substance identification) completed -- similarity-based identification
%[text] - Signal Processing Toolbox (findpeaks, smoothdata)
%[text] - Statistics and Machine Learning Toolbox (corrcoef, scoring utilities)
%[text] - No internet connection needed \
%[text] Environment: Sections 3 and 4 need the Signal Processing Toolbox. Section 5 uses the Statistics and ML Toolbox (corrcoef). You need a license for each toolbox you use.
%[text] **Estimated time:** 35 to 50 minutes
%[text] Data: `data/list/fda_drugs.csv`  -- 200 FDA-approved drugs (ChEMBL, CC-BY-SA 3.0). Columns: ChEMBLID, Name, SMILES, MolecularWeight, ALogP, HBondDonors, HBondAcceptors, TPSA, RotatableBonds
%[text] References: Gross JH (2011) Mass Spectrometry: A Textbook, 2nd ed. Springer. ISBN 978-3-642-10709-2 (monoisotopic mass, isotope patterns, ESI-MS)
%[text] Kind T & Fiehn O (2006) Metabolomic database annotations via query of elemental compositions: Mass accuracy is insufficient even at less than 1 ppm.  BMC Bioinformatics 7:234.  doi:10.1186/1471-2105-7-234 (practical limits of mass accuracy in compound identification)
%[text] Claesen J et al. (2012) Efficient method for isotopic distribution calculation for a molecular formula.  J Am Soc Mass Spectrom 23:753-763. doi:10.1007/s13361-011-0326-2
%[text] Stein SE & Scott DR (1994) Optimization and testing of mass spectral library search algorithms for compound identification. J Am Soc Mass Spectrom 5:859-866.  doi:10.1016/1044-0305(94)87009-8 (cosine similarity scoring for MS library search)
%[text] Meija J et al. (2016) Atomic weights of the elements 2013 (IUPAC Technical Report).  Pure Appl. Chem. 88:265-291. doi:10.1515/pac-2015-0305 (source of the natural isotope abundances. The IUPAC representative values are 13C 1.07%, 34S 4.25% and 37Cl 24.24%. The representative value of 13C has a range of 1.06 to 1.13%)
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
logSection("A08", "Section 0: Setup", "Analytics L3"); %[output:5cac351f]
emk.setup.initPython(); %[output:6900f6d1]
%[text] Warm up the Python/RDKit process before the main run
mol_warmup = emk.mol.fromSmiles("C");   % methane -- lightweight
clear mol_warmup;
logInfo("A08: setup complete"); %[output:0ee1f866]
%%
%[text] ## Section 1: Build the exact-mass reference table
logSection("A08", "Section 1: Build the exact-mass reference table", "Analytics L3"); %[output:80c07297]
%[text] **Concept:** monoisotopic mass vs average molecular weight
%[text] The periodic table lists 2 kinds of "mass" for each element:
%[text] **Average molecular weight (MolWt):** the weighted average of all stable isotopes using the natural abundances. Example: carbon = 12.011 g/mol (12C is 98.9%, 13C is 1.1%). Chemists use it for stoichiometry and solution preparation.
%[text] **Exact monoisotopic mass (ExactMolWt):** the mass of a molecule built only from the most abundant isotope of each element: 12C, 1H, 14N, 16O, 32S, 35Cl, ...
%[text] Example: carbon = exactly 12.000000 Da (the reference of the mass scale!). It is used in mass spectrometry because an MS instrument measures the mass-to-charge ratio (m/z) of individual ions.
%[text] Why does this distinction matter? Aspirin (C9H8O4): MolWt = 180.16 g/mol, ExactMolWt = 180.0423 Da. The difference (0.12 Da) is large enough to cause a database mismatch if you search with the wrong mass type.
%[text] For an \[M+H\]+ ion (the protonated molecule in positive-mode ESI-MS): observed m/z  =  ExactMolWt + 1.00728 (proton mass) (1.00728 Da = the proton mass; the electron mass ~0.00055 Da is negligible)
DATA_FILE = "data/list/fda_drugs.csv";
rawTbl = readtable(DATA_FILE, TextType="string");
nRaw   = height(rawTbl);
logInfo("Loaded from %s: %d rows", DATA_FILE, nRaw); %[output:3a3298eb]
%[text] Calculate the exact mass and molecular formula of each compound
exactMass = nan(nRaw, 1);
formula   = strings(nRaw, 1);
valid     = false(1, nRaw);
logInfo("Calculating exact masses (may take about 30 seconds)..."); %[output:55caa6a0]
for k = 1:nRaw
    try
        mol          = emk.mol.fromSmiles(rawTbl.SMILES(k));
        d            = emk.descriptor.calculate(mol, ["ExactMolWt","MolFormula"]);
        exactMass(k) = d.ExactMolWt;
        formula(k)   = d.MolFormula;
        valid(k)     = true;
    catch ME
        logWarn("Row %d (%s): %s", k, rawTbl.Name(k), ME.message);
    end
end
validIdx = find(valid);
refTbl = table( ...
    rawTbl.Name(validIdx), ...
    rawTbl.SMILES(validIdx), ...
    formula(validIdx), ...
    exactMass(validIdx), ...
    VariableNames=["Name","SMILES","Formula","ExactMass"]);
nRef = height(refTbl);
logInfo("Reference table: %d compounds", nRef); %[output:2d239911]
%[text] Preview
disp(refTbl(1:5, ["Name","Formula","ExactMass"])); %[output:7b5e6a97]
%%
%[text] ## Section 2: Simulate 5 unknown ESI-MS spectra
logSection("A08", "Section 2: Simulate 5 unknown ESI-MS spectra", "Analytics L3"); %[output:888df928]
%[text] **Concept:** ESI-MS spectra and isotope clusters
%[text] In electrospray ionization (ESI), a molecule gains a proton and forms an \[M+H\]+ ion (positive mode). The MS detector measures the m/z of each ion.
%[text] A real spectrum has 3 main features:
%[text] 1. The molecular ion cluster: \[M+H\]+ at the exact mass + 1.00728 Da, with M+1 and M+2 isotope peaks on the high side (see Section 5 for their origin).
%[text] 2. Fragment ions: low-m/z peaks from in-source or MS/MS fragmentation.
%[text] 3. Baseline noise: electronic noise + chemical background. \
%[text] Here we generate a synthetic spectrum for each unknown drug:
%[text] - Gaussian peaks for \[M+H\]+, M+1 and M+2
%[text] - small fragment ions for M - 18 (loss of H2O) and M - 44 (loss of CO2) (simulating realistic fragmentation; strictly only when the drug has the relevant functional groups -- here we include them for all, as a simplification)
%[text] - uniform random noise added to the baseline \
%[text] The synthesis is deterministic (fixed rng seed), so the results are reproducible.
PROTON_MASS  = 1.007276;   % Da
MZ_SIGMA_LR  = 0.3;        % Da -- simulated low-resolution peak width (FWHM ~0.7 Da)
NOISE_LEVEL  = 0.03;       % fraction of the base peak
N_UNKNOWNS   = 5;
%[text] Select N\_UNKNOWNS drugs distributed evenly over the reference table (a fixed selection -- independent of rng)
unknownIdx = round(linspace(ceil(nRef * 0.05), floor(nRef * 0.95), N_UNKNOWNS));
unknownNames    = refTbl.Name(unknownIdx);
unknownFormulas = refTbl.Formula(unknownIdx);
unknownMass     = refTbl.ExactMass(unknownIdx);
logInfo("Selected unknowns:"); %[output:8dd22fdb]
for k = 1:N_UNKNOWNS %[output:group:827070f1]
    logInfo("  Unknown %d: %s  (%.4f Da, formula %s)", ... %[output:71bba594]
        k, unknownNames(k), unknownMass(k), unknownFormulas(k)); %[output:71bba594]
end %[output:group:827070f1]
% Generate the spectra (struct array: .mz, .intensity)
rng(2026);   % fixed seed for reproducible noise
spectra = cell(1, N_UNKNOWNS);
for k = 1:N_UNKNOWNS
    mH    = unknownMass(k) + PROTON_MASS;  % [M+H]+ m/z
    fc    = parseFormula(unknownFormulas(k));
    iso   = isoPattern(fc);                 % [M, M+1, M+2] relative intensities
    % Peak positions and relative intensities
    pkMz  = [mH,          mH+1,       mH+2, ...   % isotope cluster
             mH-18,       mH-44];                  % common neutral losses
    pkInt = [iso(1),      iso(2),     iso(3), ...
             iso(1)*0.35, iso(1)*0.15];
    % keep only peaks in the valid m/z range (50 Da or more)
    keep  = pkMz > 50;
    spectra{k} = simulateSpectrum(pkMz(keep), pkInt(keep), ...
                     [max(50, mH-80), mH+10], MZ_SIGMA_LR, NOISE_LEVEL);
end
%[text] Visualise Unknown 1 as an example
figure("Name","A08: sample spectrum (unknown 1)"); %[output:17994d85]
plot(spectra{1}.mz, spectra{1}.intensity, "b-", LineWidth=0.8); %[output:17994d85]
xlabel("m/z"); ylabel("Relative intensity"); %[output:17994d85]
title(sprintf("Simulated ESI-MS spectrum -- unknown 1 (label hidden)")); %[output:17994d85]
grid on; %[output:17994d85]
%%
%[text] ## Section 3: Peak detection with the Signal Processing Toolbox
logSection("A08", "Section 3: Peak detection with the Signal Processing Toolbox", "Analytics L3"); %[output:7ab7036f]
%[text] **Concept:** findpeaks and smoothdata
%[text] A raw mass spectrum contains noise. Before automatic peak detection, apply smoothdata() with the "gaussian" method to reduce high-frequency noise without distorting the peak shape.
%[text] findpeaks() detects local maxima subject to the following constraints:
%[text] - `MinPeakHeight` -- ignore noise spikes below this level
%[text] - `MinPeakProminence` -- exclude shoulder features that are not true peaks
%[text] - `MinPeakDistance` -- the minimum spacing between neighboring detected peaks \
%[text] In mass spectrometry, isotope peaks are 1 Da apart (singly charged ions), so MinPeakDistance has to be a little smaller than 1 Da.
MIN_PEAK_HEIGHT      = 0.05;   % 5% of the normalized intensity
MIN_PEAK_PROMINENCE  = 0.04;
MIN_PEAK_DISTANCE    = 0.8;    % Da -- must be below 1 to resolve isotope peaks
%[text] Demonstration on unknown 1
sp1       = spectra{1};
smoothInt = smoothdata(sp1.intensity, "gaussian", 5);
[pkHeight, pkLoc] = findpeaks(smoothInt, sp1.mz, ...
    "MinPeakHeight",     MIN_PEAK_HEIGHT, ...
    "MinPeakProminence", MIN_PEAK_PROMINENCE, ...
    "MinPeakDistance",   MIN_PEAK_DISTANCE);
%[text] Normalise
pkHeight = pkHeight / max(pkHeight);
logInfo("Unknown 1: detected %d peaks", numel(pkLoc)); %[output:3819a332]
if numel(pkLoc) > 0 %[output:group:55b2e6f7]
    logInfo("  Detected m/z values: %s", strjoin(string(round(pkLoc, 3)), ", ")); %[output:91b1389c]
end %[output:group:55b2e6f7]
% The molecular ion [M+H]+ = the strongest peak of the high-m/z cluster (within
% 3 Da of the highest detected m/z). Using only max(pkLoc) would
% pick the M+2 isotope peak for Cl/S compounds (example: furosemide M+2 ~ 39%), which would give
% a systematic 2 Da error in the back-calculated neutral mass.
highMzMask  = pkLoc >= max(pkLoc) - 3;
clusterHts  = pkHeight(highMzMask);
clusterLocs = pkLoc(highMzMask);
[~, iM]     = max(clusterHts);
mH_obs_1    = clusterLocs(iM);
logInfo("Unknown 1: extracted [M+H]+ = %.4f Da", mH_obs_1); %[output:19db3aa8]
%[text] Visualise raw vs smoothed + detected peaks
figure("Name","A08: peak detection (unknown 1)"); %[output:76aabb84]
plot(sp1.mz, sp1.intensity, Color=[0.7 0.7 0.7], DisplayName="Raw"); hold on; %[output:76aabb84]
plot(sp1.mz, smoothInt,     "b-", LineWidth=1.2, DisplayName="Smoothed"); %[output:76aabb84]
plot(pkLoc,  pkHeight,      "rv", MarkerSize=8, MarkerFaceColor="r", ... %[output:76aabb84]
     DisplayName="Detected peaks"); %[output:76aabb84]
xlabel("m/z"); ylabel("Relative intensity"); %[output:76aabb84]
title("Unknown 1 -- raw, smoothed and detected peaks"); %[output:76aabb84]
legend; grid on; %[output:76aabb84]
%[text] Extract the approximate \[M+H\]+ of all unknowns with findpeaks.
%[text] The grid step of ~0.018 Da limits the accuracy to ~50-100 ppm --
%[text] enough for the 0.5 Da low-resolution search below but not for the 5 ppm high-resolution search.
mH_obs = nan(1, N_UNKNOWNS);
for k = 1:N_UNKNOWNS
    sp = spectra{k};
    sm = smoothdata(sp.intensity, "gaussian", 5);
    [pks, locs] = findpeaks(sm, sp.mz, ...
        "MinPeakHeight",     MIN_PEAK_HEIGHT, ...
        "MinPeakProminence", MIN_PEAK_PROMINENCE, ...
        "MinPeakDistance",   MIN_PEAK_DISTANCE);
    if ~isempty(locs)
        highMzMask  = locs >= max(locs) - 3;   % molecular ion cluster window
        clusterLocs = locs(highMzMask);
        [~, iM]     = max(pks(highMzMask));     % the M peak is stronger than M+2
        mH_obs(k)   = clusterLocs(iM);
    end
end
%[text] Simulate a calibrated high-resolution mass reading (Sections 4 to 6).
%[text] A real Orbitrap/Q-TOF reports the mass with ~1 ppm rms from internal lock-mass calibration
%[text] -- fundamentally different from the grid-limited findpeaks centroid above:
%[text] the mass analyzer (not the spectrum image) determines the accuracy.
%[text] **Model:** true \[M+H\]+ + Gaussian(0, 1 ppm) noise.
rng(99, "twister");
mH_hires = (unknownMass + PROTON_MASS)' + ...
           (unknownMass + PROTON_MASS)' .* randn(1, N_UNKNOWNS) * 1e-6;
%%
%[text] ## Section 4: Exact-mass database search
logSection("A08", "Section 4: Exact-mass database search", "Analytics L3"); %[output:37787ab6]
%[text] **Concept:** mass accuracy in ppm (parts per million)
%[text] **Mass spectrometers differ greatly in mass accuracy:**
%[text] Low resolution (single quadrupole, ion trap): ~0.2 to 0.5 Da accuracy at m/z 300 --\> ~700 to 1700 ppm. Many drugs share the same integer nominal mass. Example: the more drugs a library has, the more drugs match the same nominal mass (in the 200-drug table of this lesson, only 1 or 2 match within +-0.5 Da; see the measured output below).
%[text] High resolution (Orbitrap, Q-TOF, FT-ICR): \<5 ppm accuracy (\< 0.0015 Da at m/z 300). It narrows the candidates down (in the 200 drugs of this lesson, from 1 or 2 to 1).
%[text] **ppm error:** (observed mass - theoretical mass) / theoretical mass \* 1e6
%[text] The search uses 2 mass variables that represent 2 different instruments:
%[text] **The 2 mass variables used in this search:**
%[text] - `mH_obs(k)` -- the findpeaks centroid from the simulated spectrum (~50 to 100 ppm). Used for the low-resolution Da-window search
%[text] - `mH_hires(k)` -- the simulated Orbitrap reading: true \[M+H\]+ + 1 ppm noise. Used for the high-resolution ppm-window search \
%[text] **This separation is physically accurate:** a unit-resolution detector reports the spectral peak position (~0.5 Da accuracy), while a high-resolution instrument obtains the exact mass (~1 to 5 ppm) through internal mass calibration.
%[text] - `LOW_RES_TOL` = 0.50 Da (simulates a unit-resolution instrument)
%[text] - `HIGH_RES_PPM` = 5.0 ppm (simulates an Orbitrap / Q-TOF) \
LOW_RES_TOL  = 0.50;   % Da
HIGH_RES_PPM = 5.0;    % ppm
candidateCounts = zeros(N_UNKNOWNS, 2);  % [low resolution, high resolution]
for k = 1:N_UNKNOWNS %[output:group:5630356f]
    % low-resolution search (Da window) -- uses the findpeaks extraction (~50 to 100 ppm)
    lowResCand = [];
    if ~isnan(mH_obs(k))
        mNeutral_lr = mH_obs(k) - PROTON_MASS;
        daDiff      = abs(refTbl.ExactMass - mNeutral_lr);
        lowResCand  = find(daDiff <= LOW_RES_TOL);
    end
    % high-resolution search (ppm window) -- uses the calibrated instrument reading (~1 ppm)
    mNeutral_hr = mH_hires(k) - PROTON_MASS;
    ppmDiff     = abs(refTbl.ExactMass - mNeutral_hr) ./ refTbl.ExactMass * 1e6;
    highResCand = find(ppmDiff <= HIGH_RES_PPM);
    candidateCounts(k, :) = [numel(lowResCand), numel(highResCand)];
    logInfo("Unknown %d (high-resolution [M+H]+ = %.4f, neutral = %.4f Da):", ... %[output:87a3bed7] %[output:3bd3b905] %[output:53cf25ec] %[output:2bd8818f] %[output:1eb62707]
        k, mH_hires(k), mNeutral_hr); %[output:87a3bed7] %[output:3bd3b905] %[output:53cf25ec] %[output:2bd8818f] %[output:1eb62707]
    logInfo("  Low resolution (+-%.2f Da): %d candidates", LOW_RES_TOL, numel(lowResCand)); %[output:7188b7e8] %[output:6ac4efe0] %[output:4a4b6b3e] %[output:578c4f8e] %[output:59b44f39]
    logInfo("  High resolution (%.1f ppm): %d candidates", HIGH_RES_PPM, numel(highResCand)); %[output:2f028e0a] %[output:77f92773] %[output:4882e830] %[output:709f921a] %[output:925e52a6]
end %[output:group:5630356f]
%[text] Summary bar chart
figure("Name","A08: candidates by resolution"); %[output:31c81f0d]
bar(1:N_UNKNOWNS, candidateCounts); %[output:31c81f0d]
legend(sprintf("Low resolution (+-%.2f Da)", LOW_RES_TOL), ... %[output:31c81f0d]
       sprintf("High resolution (%.0f ppm)", HIGH_RES_PPM)); %[output:31c81f0d]
xlabel("Unknown sample"); ylabel("Number of database candidates"); %[output:31c81f0d]
title("Candidate reduction: low-resolution vs high-resolution MS"); %[output:31c81f0d]
grid on; %[output:31c81f0d]
%%
%[text] ## Section 5: Isotope pattern scoring
logSection("A08", "Section 5: Isotope pattern scoring", "Analytics L3"); %[output:582af15e]
%[text] **Concept:** the isotope cluster as a structural fingerprint
%[text] Every element has a characteristic distribution of naturally occurring isotopes. The relative intensities of the M, M+1 and M+2 peaks encode the elemental composition of the molecule.
%[text] **Main contributions (for a singly charged organic drug molecule):**
%[text] **M+1 relative abundance (% of M):**
%[text] - 13C: 1.1% per carbon atom (the dominant contribution)
%[text] - 15N: 0.366% per nitrogen atom
%[text] - 2H: 0.015% per hydrogen atom
%[text] - 17O: 0.038% per oxygen atom \
%[text] M+1% ~ 1.10\*nC + 0.37\*nN + 0.015\*nH + 0.04\*nO
%[text] **M+2 relative abundance (% of M):**
%[text] - 13C^2 contribution (binomial): (1.10\*nC)^2 / 200
%[text] - 18O: 0.205% per oxygen atom
%[text] - 34S: 4.25% per sulfur atom (large -- S is an identifier!) (the raw abundance is used as it is. The strict ratio is 4.47%. See the note on the local functions at the end)
%[text] - 37Cl: ~32.0% per chlorine atom (very large -- Cl is highly discriminating) \
%[text] Derivation: M+2/M = p(37Cl)/p(35Cl) = 24.24%/75.76% = 32.0%. Gross (2011) Table 3.2 approximates it as 32.7% (difference \< 2.2%).
%[text] Note: 24.24% is the natural abundance of 37Cl (IUPAC); 32.0% is the relative intensity of M+2 (normalized to the 35Cl monoisotopic peak).
%[text] M+2% ~ (1.10\*nC)^2/200 + 0.21\*nO + 4.25\*nS + 32.7\*nCl
%[text] A molecule containing Cl or S shows an unusually large M+2 peak. A drug with one Cl atom shows an M:M+2 ratio of about 3:1, which is unmistakable in the spectrum.
%[text] **Scoring strategy:** the cosine similarity between the observed isotope vector \[I\_M, I\_{M+1}, I\_{M+2}\] (normalized) and the theoretical vector of each candidate.
%[text] **For each unknown:** extract the observed isotope cluster from the spectrum and score all the high-resolution candidates by isotope cosine similarity.
isoScoreTbls = cell(1, N_UNKNOWNS);
for k = 1:N_UNKNOWNS
    % use the calibrated mass for candidate selection and isotope window targeting
    mNeutral   = mH_hires(k) - PROTON_MASS;
    ppmDiff    = abs(refTbl.ExactMass - mNeutral) ./ refTbl.ExactMass * 1e6;
    candIdx    = find(ppmDiff <= HIGH_RES_PPM);
    if isempty(candIdx), continue; end
    % observed isotope intensities (M, M+1, M+2) from the smoothed spectrum
    sp     = spectra{k};
    smInt  = smoothdata(sp.intensity, "gaussian", 5);
    smInt  = smInt / max(smInt);   % normalise to 1
    obsIso = zeros(1, 3);
    for ishift = 0:2
        targetMz       = mH_hires(k) + ishift;
        [~, bestPt]    = min(abs(sp.mz - targetMz));
        obsIso(ishift+1) = max(smInt(max(1,bestPt-3):min(end,bestPt+3)));
    end
    if obsIso(1) < 1e-6, obsIso(1) = 1; end  % guard against division by zero
    obsIso = obsIso / obsIso(1);              % normalize relative to the M peak
    % score each candidate
    nCand  = numel(candIdx);
    scores = nan(nCand, 1);
    for ci = 1:nCand
        fc        = parseFormula(refTbl.Formula(candIdx(ci)));
        theoIso   = isoPattern(fc);   % [1, M+1/M, M+2/M]
        % cosine similarity
        scores(ci) = dot(obsIso, theoIso) / ...
                     (norm(obsIso) * max(norm(theoIso), 1e-12));
    end
    [scoresSorted, sortOrd] = sort(scores, "descend");
    isoScoreTbls{k} = table( ...
        refTbl.Name(candIdx(sortOrd)), ...
        refTbl.Formula(candIdx(sortOrd)), ...
        refTbl.ExactMass(candIdx(sortOrd)), ...
        ppmDiff(candIdx(sortOrd)), ...
        scoresSorted, ...
        VariableNames=["Name","Formula","ExactMass","ppmError","IsoScore"]);
end
%[text] Show ranked candidates for Unknown 1
logInfo("Unknown 1 -- high-resolution candidates ranked by isotope score:"); %[output:928f14ba]
if ~isempty(isoScoreTbls{1}) %[output:group:8a018357]
    disp(isoScoreTbls{1}(1:min(5,height(isoScoreTbls{1})), :)); %[output:39cd01e1]
end %[output:group:8a018357]
%%
%[text] ## Section 6: The full identification workflow
logSection("A08", "Section 6: The full identification workflow", "Analytics L3"); %[output:724990e2]
%[text] **Concept:** compound identification by combining mass + isotope evidence
%[text] **Apply the full workflow in order:**
%[text] - Step 1: extract \[M+H\]+ from the raw spectrum (findpeaks)
%[text] - Step 2: back-calculate the neutral exact mass (subtract the proton)
%[text] - Step 3: high-resolution mass search (5 ppm window)
%[text] - Step 4: rank the remaining candidates by isotope score (cosine similarity)
%[text] - Step 5: choose the top candidate as the identification \
%[text] The final identification is compared with the known true identity (stored in unknownNames) to calculate the identification accuracy.
%[text] **Relation to S05 (unknown substance identification):** S05 used fingerprint similarity (Tanimoto) to identify an unknown compound from a structure database. A08 uses a physical signal (the mass spectrum) to reach the same goal without needing structural knowledge of the unknown beforehand. In practice the two approaches are complementary: MS provides the exact mass and the isotope formula, and FP similarity confirms the match when the SMILES of a reference library is available.
logInfo("=== Full identification workflow ==="); %[output:3f8b9517]
nCorrect = 0;
resultRows = cell(N_UNKNOWNS, 1);
for k = 1:N_UNKNOWNS %[output:group:66ab561f]
    if isempty(isoScoreTbls{k})
        logWarn("Unknown %d: not enough data for identification", k);
        continue;
    end
    predicted = isoScoreTbls{k}.Name(1);   % top-ranked candidate
    trueID    = unknownNames(k);
    correct   = strcmpi(predicted, trueID);
    if correct, nCorrect = nCorrect + 1; end
    resultRows{k} = {k, trueID, predicted, ...
                     isoScoreTbls{k}.ppmError(1), ...
                     isoScoreTbls{k}.IsoScore(1), correct};
    resultLabel = " WRONG"; if correct, resultLabel = " CORRECT"; end
    logInfo("Unknown %d:  true=%s  predicted=%s  [%s]", ... %[output:06f03e43]
        k, trueID, predicted, resultLabel); %[output:06f03e43]
end %[output:group:66ab561f]
%[text] Summary table
validRows = find(~cellfun(@isempty, resultRows));
if ~isempty(validRows) %[output:group:7485944e]
    resultTbl = cell2table(vertcat(resultRows{validRows}), ...
        VariableNames=["Unknown","TrueID","Predicted","ppmError","IsoScore","Correct"]);
    disp(resultTbl); %[output:732a420a]
    logInfo("Identification accuracy: %d / %d = %.0f%%", ... %[output:448661d1]
        nCorrect, numel(validRows), nCorrect/numel(validRows)*100); %[output:448661d1]
end %[output:group:7485944e]
%[text] **Limits of this use:**
%[text] - Here the theoretical RDKit ExactMolWt is used in place of an observed value. A real measurement has an instrument error, so add a small random number (for example 2 mDa) to mH\_obs and check how the identification accuracy changes.
%[text] - The isotope cosine similarity is between 0 and 1, and the closest candidate is returned even for a substance that is not in the DB. To answer "not in the DB", set a threshold on the score and reject a candidate that does not meet it.
%[text] - The Tanimoto similarity of S05 is a way to find structurally close analogs, while A08 is a way to narrow down the molecular formula by mass and isotope pattern; they answer different questions. Identifying an unknown substance combines both. \
%%
%[text] ## Local functions
logSection("A08", "Local functions", "Analytics L3"); %[output:525d87dc]
function spectrum = simulateSpectrum(peakMz, peakInt, mzRange, sigma, noiseLevel)
%[text] SIMULATESPECTRUM  generates a synthetic mass spectrum with Gaussian peaks.
%[text] spectrum = simulateSpectrum(peakMz, peakInt, mzRange, sigma, noiseLevel)
%[text] **Inputs:**
%[text] - `peakMz` -- 1xN vector of peak center m/z values (Da)
%[text] - `peakInt` -- 1xN vector of relative peak intensities (0 to 1)
%[text] - `mzRange` -- range of the spectrum axis \[mzMin, mzMax\]
%[text] - `sigma` -- Gaussian width (Da); FWHM = 2.355\*sigma; sigma = 0.3 Da --\> FWHM = 0.71 Da (simulates low-resolution ESI)
%[text] - `noiseLevel` -- uniform noise amplitude as a fraction of the base peak \
%[text] **Output:** spectrum   -- a struct with the fields .mz (1x5000) and .intensity (1x5000)
%[text] **About the intensity range:** the Gaussian components are normalized to \[0, 1\] before the noise is added. After adding the uniform noise (noiseLevel = 0.03), the maximum intensity reaches up to 1.03. This is physically realistic (random noise sits on top of the peak apex) and intentional. A caller that needs a strict \[0, 1\] range should divide by max(spectrum.intensity) afterwards.
    mz        = linspace(mzRange(1), mzRange(2), 5000);
    intensity = zeros(1, 5000);
    for i = 1:numel(peakMz)
        intensity = intensity + peakInt(i) * ...
            exp(-0.5 * ((mz - peakMz(i)) / sigma).^2);
    end
    if max(intensity) > 0
        intensity = intensity / max(intensity);
    end
    intensity = intensity + noiseLevel * rand(1, 5000);
    spectrum  = struct("mz", mz, "intensity", intensity);
end
function counts = parseFormula(formulaStr)
%[text] PARSEFORMULA  extracts the element counts from a molecular formula string.
%[text] counts = parseFormula("C20H25N3O2"). Returns a struct with the fields C, H, N, O, S, Cl, F, Br, P, I (all double). An element that is not present is 0.
%[text] **Regular expression:** (\[A-Z\]\[a-z\]?)(\\d\*)
%[text] - \[A-Z\]\[a-z\]? matches an element symbol: 1 capital letter + an optional lowercase letter --\> catches 2-letter symbols correctly: Cl, Br and so on
%[text] - "Cl" matches as the token {"Cl",""}, not {"C",""} + {"l",""}
%[text] - (\\d\*) matches the count digits; an empty string --\> treated as 1 \
%[text] Verified examples (the Hill notation returned by RDKit rdMolDescriptors):
%[text] - "CH4" --\> C:1, H:4
%[text] - "C9H8O4" --\> C:9, H:8, O:4 (aspirin)
%[text] - "C6H5Cl" --\> C:6, H:5, Cl:1 (chlorobenzene -- a 2-letter element is OK)
%[text] - "CCl4" --\> C:1, Cl:4 (carbon tetrachloride)
%[text] - "H2O" --\> H:2, O:1 (no digit on the last element -- the guard is OK) \
%[text] **Edge cases:**
%[text] - the empty string "" --\> all counts 0 (tokens = {}; the loop is not entered)
%[text] - an unknown element --\> silently ignored by the isfield guard (for example "Fe", "Mg" from inorganic impurities) \
    counts = struct("C",0,"H",0,"N",0,"O",0,"S",0,"Cl",0,"F",0,"Br",0,"P",0,"I",0);
    tokens = regexp(char(formulaStr), "([A-Z][a-z]?)(\d*)", "tokens");
    for i = 1:numel(tokens)
        elem = tokens{i}{1};
        n    = tokens{i}{2};
        if isempty(n), n = "1"; end
        if isfield(counts, elem)
            counts.(elem) = counts.(elem) + str2double(n);
        end
    end
end
function rel = isoPattern(fc)
%[text] ISOPATTERN  calculates the relative isotope intensities of M, M+1 and M+2.
%[text] rel = isoPattern(fc). fc  -- the element-count struct from parseFormula(); rel -- \[1, M+1/M, M+2/M\] (normalized to M = 1.0)
%[text] Approximate formulas (Gross 2011, chapter 3; valid for fewer than 100 carbon atoms): M+1% = 1.1\*nC + 0.366\*nN + 0.015\*nH + 0.038\*nO; M+2% = (1.1\*nC)^2/200 + 0.205\*nO + 4.25\*nS + 32.7\*nCl
%[text] **Origin of the coefficients:**
%[text] - 13C: the conventional value 1.1% used by Gross (2011) is adopted, so the M+1 contribution = 1.1% per C. The IUPAC representative value (Meija et al. 2016 / CIAAW) is an abundance of 1.07% (sample-dependent range 1.06 to 1.13%), which is about 1.08% as a ratio to 12C. Mass spectrometry textbooks usually round it to 1.1%, so this lesson follows that. Writing it to the third decimal place looks precise, but the abundance of 13C itself varies between samples, so regard it as 2 significant digits.
%[text] - 34S: 4.25% natural abundance --\> the M+2 contribution = 4.25% per S is used. Note: this is treated differently from Cl. Strictly, the M+2 contribution is also a ratio, and p(34S)/p(32S) = 4.25/94.99 \* 100 = 4.47% would be the correct value. The difference between 4.25 and 4.47 is about 5% in relative terms, which is negligible for the simple rule of this lesson (the approximation of M+1 and M+2), so 4.25 is used as the coefficient as it is, following the textbook convention. When accuracy is needed for a molecule rich in S, replace it with 4.47 or calculate the isotope pattern directly.
%[text] - 37Cl: 24.24% natural abundance. M+2 contribution = p(37Cl)/p(35Cl) \* 100 = 24.24/75.76 \* 100 = 32.0% per Cl. Note: 32.0% is the value calculated from the abundances; 32.7% is used here following Gross (2011) Table 3.2. The difference is \< 2.2%. The "37Cl 24.24%" of the reference is the raw natural abundance; the M+2 coefficient is not an abundance but the ratio 37Cl/35Cl. \
%[text] **Cross-validation reference values** (calculated with the 1.1% coefficient):
%[text] - CH4 (C:1, H:4): rel ~ \[1.000, 0.01160, 0.00006\]; M+1% = 1.100 + 0.060 = 1.160%; M+2% = 0.006% (almost undetectable)
%[text] - C9H8O4 aspirin (C:9, H:8, O:4): rel ~ \[1.000, 0.10172, 0.01310\]; M+1% = 9.900 + 0.120 + 0.152 = 10.172%; M+2% = (9.900)^2/200 + 0.205\*4 = 0.490 + 0.820 = 1.310% \
%[text] C6H5Cl chlorobenzene (C:6, H:5, Cl:1):
%[text] - rel ~ \[1.000, 0.06675, 0.32918\]
%[text] - M+1% = 6.600 + 0.075 = 6.675%
%[text] - M+2% = (6.600)^2/200 + 32.7 = 0.218 + 32.7 = 32.918%
%[text] - M:M+2 ratio = 1:0.329 confirms the "Cl 3:1 rule" (Gross 2011 p.95) \
    m1pct = 1.1*fc.C + 0.366*fc.N + 0.015*fc.H + 0.038*fc.O;
    m2pct = (1.1*fc.C)^2 / 200 + 0.205*fc.O + 4.25*fc.S + 32.7*fc.Cl;
    rel = [1.0, m1pct/100, m2pct/100];
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:5cac351f]
%   data: {"dataType":"text","outputData":{"text":"[15:29:04][INFO]  --- A08 | Section 0: Setup  [Analytics L3] ---\n","truncated":false}}
%---
%[output:6900f6d1]
%   data: {"dataType":"text","outputData":{"text":"[15:29:04][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:0ee1f866]
%   data: {"dataType":"text","outputData":{"text":"[15:29:04][INFO]  A08: setup complete\n","truncated":false}}
%---
%[output:80c07297]
%   data: {"dataType":"text","outputData":{"text":"[15:29:04][INFO]  --- A08 | Section 1: Build the exact-mass reference table  [Analytics L3] ---\n","truncated":false}}
%---
%[output:3a3298eb]
%   data: {"dataType":"text","outputData":{"text":"[15:29:04][INFO]  Loaded from data\/list\/fda_drugs.csv: 200 rows\n","truncated":false}}
%---
%[output:55caa6a0]
%   data: {"dataType":"text","outputData":{"text":"[15:29:04][INFO]  Calculating exact masses (may take about 30 seconds)...\n","truncated":false}}
%---
%[output:2d239911]
%   data: {"dataType":"text","outputData":{"text":"[15:29:27][INFO]  Reference table: 200 compounds\n","truncated":false}}
%---
%[output:7b5e6a97]
%   data: {"dataType":"text","outputData":{"text":"          Name             Formula       ExactMass\n    ________________    _____________    _________\n\n    \"PRAZOSIN\"          \"C19H21N5O4\"      383.16  \n    \"NICOTINE\"          \"C10H14N2\"        162.12  \n    \"OFLOXACIN\"         \"C18H20FN3O4\"     361.14  \n    \"NALIDIXIC ACID\"    \"C12H12N2O3\"      232.08  \n    \"INDOMETHACIN\"      \"C19H16ClNO4\"     357.08  \n\n","truncated":false}}
%---
%[output:888df928]
%   data: {"dataType":"text","outputData":{"text":"[15:29:27][INFO]  --- A08 | Section 2: Simulate 5 unknown ESI-MS spectra  [Analytics L3] ---\n","truncated":false}}
%---
%[output:8dd22fdb]
%   data: {"dataType":"text","outputData":{"text":"[15:29:27][INFO]  Selected unknowns:\n","truncated":false}}
%---
%[output:71bba594]
%   data: {"dataType":"text","outputData":{"text":"[15:29:27][INFO]    Unknown 1: AMPHETAMINE  (135.1048 Da, formula C9H13N)\n[15:29:27][INFO]    Unknown 2: FUROSEMIDE  (330.0077 Da, formula C12H11ClN2O5S)\n[15:29:27][INFO]    Unknown 3: MORPHINE  (285.1365 Da, formula C17H19NO3)\n[15:29:27][INFO]    Unknown 4: CYPROHEPTADINE  (287.1674 Da, formula C21H21N)\n[15:29:27][INFO]    Unknown 5: CAFFEINE  (194.0804 Da, formula C8H10N4O2)\n","truncated":false}}
%---
%[output:17994d85]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aeydv48eWVb3D6hHbkuDNBNYxtpZzbMWBEjkdoCaZyUIiN9oLbTzrASxo0kIoJFMwOtoIySwRK2QHCCWgIRgQXsRwe78AQQEWGfklsaIlRhpFzFojd63v0\/59FNdXc+vfn7UvVUfy6fuueece++5n1tP1Zmnbc8v\/j9+QQACEIAABCAAgcII\/KLxCwIQgAAEIACBLQkQ3jcBCpi+T4D1IQABCEAAAhDYmgAFzNbIGAABCECgfwJkAIGxE6CAGfsdwP4hAAEIQAACBRKggCnw0EgZAv0TIAMIQAAC\/RKggOmXP6tDAAIQgAAEIHALAhQwt4DGkP4JkAEEIAABCIybAAXMuM+f3UMAAhCAAASKJEABc6tjYxAEIAABCEAAAn0SoIDpkz5rQwACEDgwgYcPHx54hfKmh0mPZ7bHpSlg9ghzCFPpg92W5r7ka\/Z31fc9XzufZfPL3iUxflNfxHe1mqPLHramX3pbIo72+AR0FsdfdfsVb5PnujHr\/MuyXDZumT3mWebf1h7z0Y6HAAXMeM567U71wHj16pW1Rfa1gw8YcKj12\/tUX9vQetLbIrv8sjdb6cskxrT9Tbt0zdkW2dvjjt3PIYdj77mE9XQuknW5Kkb31bq4EfnnWxUTsZl3uBRLgAKm2KPrJ3F98PtZmVUhAIEgoM+hJPolt0PZR8lnUGruFDClntwB8taDRP9VImlOL3v0w9dsQ1eMdIl0SVNXX7LMJnuI4iTqRxt6sy+bRLYQ9UPCtk2r\/XaNl32beRSrMZpLeoj6skdfumySsKmVXW2XKDYk\/NGPNuxqwxatbCFhi7Zpl960S19mkz2kGSeb+hLpEukS6YeUrjXC1mylS5blEr5mK13SHKN+U8In21y\/vHTpYVMbchl60N+xTrTNxcKmdpm97WvGdemKD2n6ZYu+9JCwqQ2bWvVD1G9K0y69yyc7MgwCFDDDOMe97UIvTUl88FdNrBjFSqRLpEukrxrb9mlMU2K8bIpVK5Eun\/SmyNblk22ZaExTmnExd\/ibvqYe\/nbbjNlE33Q9zaW1Il6t+rJL1A8Ju9qwRSub4tWGLVrZ5FM\/2tDVl199ifrrpBkvXaKxEuld42XvEsV22WWTb1vROOURon57DtnkD3v0ZZOoL59a9Zsim3ybiGJvO3aT+dsxzbWka\/2IUT8k7GrDFq1sMWZVq7gYo1b9drxs8oWEf1O7xil22bimL2JoyyZAAVP2+R0sez0MJKs+9PI3E2j3m75NdK0Vsi4+4qJdF9\/lV75NWRWjdVb5m\/NI74rdxKaxkmXraY62X33ZV4nme\/jwoUW7KnbdfOv87bnb8e1+O159xXTJOp\/824jWWBUvXu2Ydn\/V+LYv5lPb9u0yb3uuTfvKI2STMREb7SZjFHOovUUe0WqtkEOtGfPT9k+AAqb\/M8gmAz0E2snoIdBlb8ft2tcaWitk3XwR12zXjdnUr1zasVqny96O6+o3x2oO9ZtxsjX70hXTZZdPEv5VMYoLUXxbwkfbTUBsxUxtd0TZVu1L+wvZZDcR22w3GXeomGYeoR9qLebNjwAFTH5nMtyMLnemh+Zls\/ffh5p374nuYcLYazywo7\/N1KvGrPJtssau4zdZ47Yx2+Qmvrddpz1Oc2lttfKpbfZlO4TEOoeYW3NqD2pzkU3zUZzY5JI3edyOwCgKGN2sy\/DIJ1nmH5NdH2ixaIvst+Wgsc351O+aS\/ZmXDOm6ZO92Y8xsnX5ZFsmMbbZKlZzNW2hyy6\/+s1W+jrRWI1T246VTb62yN6OVV\/2Zqz6sku67PI37dJlU7xa9Zsim3wS6eFTv0uaMYpVvyuuD5tyUU4h6m+bh8Zo\/LpxEafYENnWjevLr9wiT7XNPNQPUZx8asMWrWzy7UM0V8yrNubc1K4xio1xtMMnMPgCRjf1u2O80cinG14i\/UbACA1i0ZYmBvnUj1a6ZFVfvpB2rOyySaQ3RbaQsLf7bbv8YYtWtraEr91GXNuufpcvbF1tc4z8q\/rytUVjlkkzthmziV0xy8a0fYqTTRK62rbIHyKf9GYrXRJ26ZJ2X7Z9i9YI0dzSm630kGW+ZXaNC1\/o6ofIFiJb6Gqb\/aYun6TLJntTNo1pPt+aY6Q3RXM3+9JlC1G\/KWFXK7vatnTZm7a2rn5IzBX9aDexR0y0GitdLEJXHymXwOALGG7Ucm9OMocABPZDgOfggiMsFiw21\/KMHHwBswo7N\/IqOvhKI8D9XNqJkS8EILALgVEXMLuAYywEIAABCByHAKtAoIsABcwllXU\/E724uDAEBtwD3APcA9wDJd4Dl6+5Qf4efQGzSfHy6aef2tnZGQID7oFR3gN89nn+lX0PfOtb35r\/R\/jQqphRFzDrihcdtqrtzz77zJ4\/f24vX77MWp4+faqUyfUA5wTbw9z7JXHV57+kfEvKFbaH+XwFV73D5i+HgV1GWcCocIlzlB4Stq720aNH9vjx46xFOSp3teS637MS077YbnuW5Lrfs2\/yhy1sdT+UeB\/o+TU0GUUB0\/7bGdFX25ShHS77gQAEIAABCAyVwCgKmKEeXntfv\/zLv2zf\/va3TW3bd\/v+YUYqx1JyFYGS8iVXndhhBLaH4apZYSsKyDYEKGC2oZV5rB4An3zySeZZ1umVlKsyLilfctWJHUZgexiumhW2ooBsQyD7AmabzRALAQhAAAIQgMA4CFDAjOOc2SUEIAABCIyLwOB3SwEz+CNmgxCAAAQgAIHhEaCAGd6ZsiMIQAAC\/RMgAwgcmAAFzIEBMz0EIAABCEAAAvsnQAGzf6bMCAEI9E+ADCAAgYEToIAZ+AGzPQhAAAIQgMAQCVDADPFU2VP\/BMgAAhCAAAQOSoAC5qB4mRwCEIAABCAAgUMQoIA5BNX+5yQDCEAAAhCAwKAJUMAM+njZHAQgAAEIQGCYBA5TwAyTFbuCAAQgAAEIQCATAhQwmRwEaUAAAhCAAAQgsDkBCpjNWREJAQhAAAIQgEAmBChgMjkI0oAABCDQPwEygEA5BChgyjkrMoUABCAAAQhA4B0BCph3IGggAIH+CZABBCAAgU0JUMBsSoo4CEAAAhCAAASyIUABk81RkEj\/BMgAAhCAAARKIUABU8pJkScEIAABCEAAAlcEKGCuUPSvkAEEIAABCEAAApsRoIDZjBNREIAABCAAAQhkRKBRwGSUFalAAAIQgAAEIACBFQQoYFbAwQUBCEAAAhBYS4CAXghQwPSCnUUhAAEIQAACENiFAAXMLvQYCwEIQKB\/AmQAgVESoIAZ5bGzaQhAAAIQgEDZBChgyj4\/sodA\/wTIAAIQgEAPBChgeoDOkhCAAAQgAAEI7EaAAmY3fozunwAZQAACEIDACAlQwIzw0NkyBCAAAQhAoHQCFDC7niDjIQABCEAAAhA4OgEKmKMjZ0EIQAACEIAABHYlQAGzK0HGQwACEIAABCBwdAIUMJfIHz58eHnlNwQgAAEIjIHAN79p5j6GnQ57j6MvYChehn2DszsIQAACbQIptS30SyQw+gLm1atXJZ4bOUMAAoUTIP1+Cbj3uz6r705g9AXM7giZAQIQgAAEIACBYxOggNmQ+MXFhYW8ffvWEBiUfQ9wfpzfeO8BPfb\/4R+Gu\/94V6nVXocqFDAbnuyTJ0\/s7OxsLs+ePbPXr19nJ7pZ37x5k11eXaxKylX5l5QvuR7uswnbYbDVY\/9nP\/vprZ+Vud8HL168mL+r9M7Su0v7HaJQwGx4qs+fP7eXL1\/OZTab2YMHD7KT+\/fv271797LLq4tVSbkq\/5LyJdfDfTZhOwy2euy\/\/\/4v3fpZmft9oHdUvK+ePn2q7Q5SKGA2PNZHjx7Z48eP5zKZTOz09DQ7uXv3rt25cye7vLpYlZSr8i8pX3I93GcTtuWzffPmdP7UPzk5ufWzMvf7QO+oeF\/p3WUD\/TXSAmagp8m2IAABCEBgIwKff75RGEEZE6CAuTwc\/ir1JQR+QwACEIAABNYRyMhPAZPRYZAKBCAAAQgcloD7Yedn9uMRoIA5HmtWggAEIACB3QgwGgJXBChgrlCgQAACEIAABCBQCgEKmFJOijwhAIH+CZDBYAi4D2Yro90IBcxoj56NQwACEIAABMolQAFT7tmR+fgIsGMIQAACEHhHgALmHQgaCEAAAhCAAATKIUABU85Z9Z8pGUAAAhCAAAQyIUABk8lBkAYEIAABCEAAApsTKKmA2XxXREIAAhCAAAQ6CLh3GDEVSYACpshjI2kIQAACEIDApgSGGUcBM8xzZVcQgAAEIACBQROggBn08bI5CEAAAv0TIAMIHIIABcwhqDInBCAAAQhAAAIHJUABc1C8TA4BCPRPgAwgcJ3AZHK9T69MAhQwZZ4bWUMAAhCAwA4E3HcYzNAsCFDAZHEMJDFkAuwNAhCAAAT2T4ACZv9MmRECEIAABCAAgQMToIA5MOD+pycDCEAAAhBoEphMmj30UglQwJR6cuQNAQhAAAJbE3DfeggDMiVw8AIm032TFgQgAAEIjJiA+4g3P5CtU8AM5CDZBgQgAAEIDIoAm1lDgAJmDSDcEIAABCAAAQjkR4ACJr8zISMIQAAC\/RMgAwhkToACJvMDIj0IQAACENgvgclkv\/MxWz8EKGD64c6qEIDAagJ4IQABCKwkQAGzEg9OCEAAAhAYEoHPPx\/Sbsa9FwqYcZ8\/u19GADsEIDBYAh9\/PNitjWpjFDCjOm42CwEIQAACEBgGAQqYPM+RrCAAAQhAAAIQWEGAAmYFHFwQgAAEIAABCORJoLuAyTNXsoIABCAAAQjsTGAy2XkKJsiAAAVMBodAChCAAAQgMAwC7OJ4BChgjsealSAAAQhAAAIQ2BMBCpg9gWQaCEAAAv0TIINtCLhvE01sbgQoYHI7EfKBAAQgAAEIQGAtgcEXMA8fPjTJMhLySZb5sUMAApsTIBICuRNwzz1D8tuUwKALGBUmr169Mon0NhTZ5JNIb\/vpQwACEIAABCCQJ4FiChgVGJI8MZJVHgTIAgIQgAAExkKgmAJG35JIVMRIxnJA7BMCEIAABPZPYDLZ\/5zMeFwCxRQwgUVFjERFjCTst2mb80hfNcfFxYWFvH371roEG1y4B7gHuAfyvgf0nNcZRSt9aBLvKrXa51CluAJGRYtEBYdE+m0PR2M1h0T6qnmePHliZ2dnc3n27Jm9fv06O9HN+ubNm+zy6mJVUq7Kv6R8yfVwn03Yls\/2v\/\/7K\/vyy\/+c\/0foF198cavnZe73wYsXL+bvKr2z9O5a9W7LxHerNIopYFRgSFRsSGK30mWP\/qHa58+f28uXL+cym83swYMH2cn9+\/ft3r172eXVxaqkXJV\/SfmS6+E+m7Atn+17753YBx98aCcnJ7d+XuZ+H+gdFe+rp0+fHuq12Pu8xRQwKlQkXcSW2btib2t79OiRPX78eC6TycROT0+zk7t379qdO3eyy6uLVUm5Kv+S8iXXw302VoTN9wAAEABJREFUYVs+WxUuEr0L3rx5t58tn+e53wd6R8X7Su8u7XWIUkwB0\/UtS5eteUgqbBQjkR4+9aXLJl0iXTYEAhCAAAQgAIH8CRRTwNwWpQoTSXN8sy9d0vSjQwACEDgiAZY6MoHLL9GPvCLLHYJA9gWMvh2RaPNqm0LhISoIBCAAAQhAYHwEsi9gVKRIdDRqmyIbAgEI7EiA4RCAAAQKJJB9ARNMVbiETgsBCEAAAhCAwLgJZF3AxI+LdESht1v5kKIJkDwEIACBoxPgz8EcHfneF8y6gNG3LhLtWm2XyIdAAAIQgAAEIDAuAlkXMEc5ChaBAAQgAAEIQKA4AkUVMPrxURBu6mGjhQAEIAABCEDgOAT6XqWYAkYFi36EJGChq1UfgQAEIAABCGxCwH2TKGJKIFBMAVMCTHKEAAQgAIFjEWCdsRMoroDRty7xTczYD4\/9QwACEIAABMZKoJgCRkVLs3hp6mM9PPYNAQj0R4CVyyXAX6Eu9+yamRdTwChpFTFqJU1dfQQCEIAABCAAgfEQKKqA0bcubRnPUbFTCDQJoEMAArsScN91Bsb3SaCYAkaFi751aUuf8FgbAhCAAAQgAIF+CBRTwPSDh1WXEcAOAQhAAAIQ6JMABUyf9FkbAhCAAAQgAIFbESimgNGPjvRjpHqXXCEAAQhAAAIQGDOBYgqYKF7UNmXMh8feIQABCEDgdgRG+1epb4cry1HFFDD6BqZLsqRKUhCAAAQgAAEIHJRAMQWMKMQ3L6GrRSAAAQhAoBgCJAqBvREopoBR8aJvYGLn0mWLPi0EIAABCEBgHQH3dRH4SyFQTAFTClDyhAAEMiZAahCAwGAIUMAM5ijZCAQgAAEIbEPAfZtoYnMjQAGT24mQz5AJsDcIQAACENgTgWIKmOafedGffZHIticOTAMBCEAAAhCAQEEEiilgxFQFS1NkQ7YgQCgEIAABCBj\/BswwboJiChh949JG3mVrx9CHAAQgAAEIQGB4BI5ZwAyPHjuCAAQgAAEIQKAXAtkXMPqWRSI6apuiHyfJjkAAAhCAAASGS4CddRHIvoBRkSJR8mqbIhsCAQhAAAIQ2JbAxx9vO4L43AhkX8AEMBUuodNCAAIQgMDxCLASBHIkUEwBI3jNHx+FLjsCAQhAAAIQWEfAfV0E\/pIIFFPAqGDRtzBtKQk2uUIAArchwBgIQAACNwkUU8DcTB0LBCAAAQhAAAJjJUABM9aTZ98bEyAQAhAYJoHPPx\/mvsayq2IKGP3oSD9G2vZgNEaybJx8kmV+7BCAAAQgAAEI5EegmAImigy1TVmFVHEqfCTS27GyySeR3vbn0ScLCEAAAhCAAATaBIopYFRkdEl7Q7fta+7bjmUcBCAAAQhAAALHJbC2gDluOtdX07ciElnVdol8u0jMucscjIUABCAAAQhA4LgEsi5g9K2IREjUdol8u0jMqUJml3kYCwEIQAAC+RM44v+JOn8YhWeYdQGTE9uLiwsLefv2rSEw4B7gHuAeKOse0DslzkyFzM9\/Xlb+kfu6Nt5VarXnoQoFzIYn++TJEzs7O5vLs2fP7PXr19mJbtY3b95kl1cXq5JyVf4l5Uuuh\/tsFsX28j+6SnkeHPMzpke+1vvJT\/7Dvvrqq1s9L3O\/D168eDF\/V+mdpXeX9jxEoYDZ8FSfP39uL1++nMtsNrMHDx5kJ\/fv37d79+5ll1cXq5JyVf4l5Uuuh\/tswrZstno+npyczJ+RH3zwoZ2ens51fca3kdzvA72j4n319OnTDd9y5YUNuoDRn2\/Rn22RSI\/jUV+6bNIl0mVbJo8ePbLHjx\/PZXL53aNu\/Nzk7t27dufOnfmHMrfc2vmUlKtyLynfTHLd6D4sKVfug9ONzlScbiPHuhf0jFd+KmTee+\/kVns6Vq7K8zaid1S8r\/TusoH+GnQBozNTYSKRHtLsS5eEjxYCEIAABCAAgfwJFFXA6JsSibBGKx2BwA0CGCAAAQhAYNAEiilgVLA0vymRLtugT4fNQQACEIDA3gi4720qJsqAQDEFTAastkmBWAhAAAIQgAAEDkiAAuaAcJkaAhCAAAQgAIFtCGweSwGzOSsiIQABCEAAAhDIhEAxBUzzz7zoz75IZMuEI2lAAAIQgMAACLCFcggUU8AIqQqWpsiGQAACEIAABG5DwP02oxiTC4FiChh94xKSCzzygAAEILBfAswGAQhsSqCYAqb5zQuFzKbHSxwEIAABCEBgmASKKWCa+KOYUSHTtKNDAAK7EWA0BCAAgVIIFFnAqHCRqJApBTR5QgACEIBA\/wQmk\/5zIIP9ECimgFHBEqLCRbIfBMySDwEygQAEIAABCGxGoJgCRgVLyGZbIwoCEIAABCCwIOC+0CeThY5WJoGsC5j4xkVoQ2+38u1LmAcCEIAABCAAgTIIZF3ANL9xCb3dloGZLCEAAQhAAAKDJdDLxrIuYHohwqIQgAAEIAABCGRPoJgCRj86atPssrVj6EMAAhCAwMAJ3HJ77rccyLAsCBRTwGRBiyQgAAEIQAACEMiCQPYFjL5lkYiW2qboz8PIjkAAAhDokQBLF0RgMikoWVJdSSD7AkZFikS7UNsU2RAIQAACEIAABMZHIPsCJo5EhUvotBCAQIMAKgQgAIEREiimgNHZNH98FLrsCAQgAAEIQGAbApPJNtHE5kigmAJGBUt8C6NWkiPQEebEliEAAQhAAAJHJ1BMAXN0MiwIAQhAAAIQgEC2BMovYLJFS2IQgAAEIJATAfecsiGXXQkUV8DoR0f6cZJE+q4AGA8BCEAAAhAYI4HS91xMAdMsVqRLSodP\/hCAAAQg0B8B9\/7WZuXdCWRdwOhblnWyOwJmgAAEIACB4xNgRQjsRiDrAkbfsqyT3bbPaAhAAAIQgAAESiSQdQFTIlByhgAEyiBAlhCAQNkEiipg4sdJQi5dLQIBCEAAAhCAwPgIFFPAqGDRj5PiiKTLFn1aCJRFgGwhAIE+CHz8cR+rsuYhCBRTwBxi88wJAQhAAALjJDCZjHPfQ9o1BcyQTnOLvRAKAQhAAAIQKJkABUzJp0fuEIAABCAAgZES6KmA2Z5288+86M++SGTbfiZGQAACEIAABCBQOoFiChiBVsHSFNnWiQodyaq4df5VY\/FBAAIQgAAEjkaAha4IZF\/AqLgIucr6nSL7O7WzkT8KHuldQcvsXbHYIAABCEAAAhDIg0DWBYyKiyhA1KovbGolsqmPQAACEIDAUQgUvcjnnxedPsm3CGRdwLRynXejcKF4mePgAgEIQAACEBglgeIKmH0WLlEMjfLk2TQESiRAzhDYMwH3PU\/IdEcjUFwBczQyrYUuLi4s5O3bt4bAgHuAe4B7oKx7QI\/15pm1+01fyXq8q9Rqj0OV0Rcw+hZGhxut9C558uSJnZ2dzeXZs2f2+vXr7EQ365s3b7LLq4tVSbkq\/3f5wnbP931JXLkPDvvMO8a98NOf\/sx+9rOfXn2O9az\/4osvrvo6403kGLlukseymBcvXszfVXpn6d2lfQ5Rsi9gVFiE6ABCj1a224p+HCXR+Gild8nz58\/t5cuXc5nNZvbgwYPs5P79+3bv3r3s8upiVVKuyr+kfMn1cJ9N2JbN9vT01H7913\/p6hmpZ\/1tnpm53wd6R8X76unTp9rmICXrAkZFxTpZdSoaG4WO9IiVLfRN20ePHtnjx4\/nMplMTB+Eo8vlh2\/Vmnfv3rU7d+5kmVs775JyVe4l5Uuupwf7DMC2bLbvvXdiJycnV\/eHXf7S53tbyf0+0Dsq3ld6d11uc5C\/sy5g9kFchYukOde6fjMWHQIQgAAEIACB\/AhsU8Dklz0ZQQACEIAABG5J4PLL9FuOZFgOBChgcjgFcoAABCBwCwLf\/KaZ+y0GMuTIBFjuEAQoYA5BlTkhAAEIHJiAu1lKB16E6SGQMQEKmIwPh9QgAAEI7IMAc0BgiAQoYIZ4quwJAhAYPAH3eosp1S3X9QTcb8a437RhKYMABUwZ50SWECiYAKlDAAIQ2D8BCpj9M2VGCEAAAgcn4F4v4V63XCEwNgIUMGM78RHuly1DYMgEPv98yLtjbxBYToACZjkbPBCAAAQgMGAC\/DswZR8uBczBz48FIAABCEAAAhDYNwEKmH0TZT4IQAACRyDgfoRFBrgE37oUdKhrUqWAWQMINwQgAAEIQAAC+RGggMnvTMgIAhCAwMYE3DcOJXA7AkRnToACJvMDIj0IQAACywjw45BlZLCPgQAFzBhOmT1CAALlEdggYxUw7hsEErKUgPtSF47MCVDAZH5ApAcBCECgiwD\/\/ksXldU299V+vGURoIAp67zIFgLHIsA6EIAABLImQAGT9fGQHAQgAIHVBNxX+\/FCYKgEKGCGerKl74v8IQCBtQQ++WRtCAEQGCwBCpjBHi0bgwAEhkzAfci7Y28QWE+AAqabEVYIQAACEIAABDImQAGT8eGQGgQgAIFVBPTXqOV31xXZlkDw23Yc8asIHM9HAXM81qwEAQhAAAIQgMCeCFDA7Akk00AAAhCAQP8E1mXAty7rCJXjp4Ap56zIFAIQgMAVgZRqlRdyzYHr+AhQwIzvzNkxBCBwMAJMDAEIHIsABcyxSLMOBCAAgT0TiG9f3Pc88Yimcx\/RZge2VQqYgR0o2xk3AXYPAQgsJ+C+3IenPAIUMOWdGRlDAAIQmBOIb2DmHS4QGBkBCpiRHfhht8vsEIDAMQi4H2OV4a\/x8cfD3+OQd0gBM+TTZW8QgAAEILCSwOefr3TjzJjAoAqYjDmTGgQgAIGDEXA\/2NSDm7j5Y7emPriNjmBDFDAjOGS2CAEIDI9AvHyjHd4O2dERCRS5FAVMkcdG0hCAAAQgsA0B9+5o92471vwJUMDkf0ZkCAEIQGApgUF8A7N0dzggsJwABcxyNnggAAEIQAACEMiUwOALmIcPH5pkGX\/5JMv82CEAgcETKG6D7tdTdr\/epweBMRAYdAGjwuTVq1cmkd4+UNnkk0hv++lDAAIQyJ0A\/5bJ5ifEj9s2Z1VC5KALmBIOgBwhYCCAwJYE3LccQDgEBkhg1AWMvnkZ4JmyJQhAYAQEmt8m8I+x3e7AmwxvNwOj+iQw6gKmT\/AZrU0qEIBAgQR4+RZ4aKS8VwIUMJc49edf1n0bc3FxYSFv3741BAbcA9wDfd0Dl48t+\/nPa\/5Nva98SlhXnNp5dtnaMSX2412lVnscqvRfwPRMdpPiRSk+efLEzs7O5vLs2TN7\/fp1dqKb9c2bN9nl1cWqpFyVf0n5kuvhPpu5sP3JT\/7Dvvrqq\/ln\/csv\/\/NK170akkuukc+69tD5\/uhHX+hRPmcWuXzxxRfzQjD6m7aHznXTPJbFvXjxYv6u0jtL7675xgd4GXUBs2nxonN\/\/vy5vXz5ci6z2cwePHiQndy\/f9\/u3buXXV5drErKVfmXlC+5Hu6zmQvbL7\/80E5PT+ef9fff\/6UrXfdqSC65Rj7r2hBQ7usAABAASURBVEPn++GHH9rJycmcWeQi27\/\/e80xbJu0h851kxwUs0z0jor31dOnT\/UKG6QMuoDRj4VUpEikxwmq39TVl4Stq3306JE9fvx4LpPLHz7r4ZGb3L171+7cuTN\/mOWWWzufknJV7iXlS66nB\/sM5MJWL+L33juZ77Op614NySXXyGdde4x87fJXO49L05xj276qf4xcV62\/zqd3VLyv9O7SHocogy5gdGAqXCTSQ6Kvtinhp4UABCCQO4H4918u\/3vK3PvItrw1xaqZdbvf9KHnT2DwBUz+R0CGEOiHgHs\/67IqBHIhoALGPZdsyGNbAhQw2xIjHgIDIfCd75ilVO5myLwmoJdwrXGFwLgIUMCM67zZLQSuCKRkltJVF6UgAvzDdQUdFqkejAAFzMHQMvGwCZS9O\/c6\/3\/6p7rlWjYB97LzP0b27stXcV\/uw5MvAQqYfM+GzCAAAQisJcCPkNYiImCgBChgCj1Y0oYABCAAAQiMmQAFzJhPn72PloB7vfWU6pZrWQTcy8o3h2zdzfi2KoeT2F8Otyxg9pcAM0EAAhCAAAT6IqCixr2v1Vl3FwIUMLvQYywECiWQkpke3ErfXVekNALT6SJj94WOljkB0tsbAQqYvaFkIgiUReCTT+p83euWKwTGSECF\/Pe+N8adl79nCpjyz5AdQGBrAvw7Ilsjy2qAu5levEoqWnf11goBHQSqyuz8vMOBKWsCFDBZHw\/JQeAwBNwPMy+zHoeA+3HWGdoq8f+P6toX\/yZSF5W8bRQweZ8P2UHgIATc62mn07o92pWFIJAZAb7ByuxAtkiHAmYLWIRCYEgEeHAP6TTZy20J\/OZv1iPdzdxrnWsZBChgyjgnstwPAWZpEIgCpmFCLYhA8\/yaekFbIFUI7ESAAmYnfAyGQJkE3M146ZV7dmVmnmfWs5lZfBbc88yRrLoJUMB0czmMlVkhkAEB9zoJPbQl\/OHFmgfXYRNY9TfvfvjDeu\/udcu1DAIUMGWcE1lCYG8E3BdT6W9luC\/6aOUScC83974zVyEvce87E9ZfRqDLTgHTRQUbBEZCQA\/tkWx1UNtsn5v67oPaIpuBwFoCFDBrEREAgWERcF\/shxffgkXpmnvpOzhs\/u6r59dnYfmPmVaPxdsPAQqYfrizKgR6JaCHda8JsDgEeiDAfd8D9AMuSQFzQLhMDYFcCfAgz\/VkuvNqWt2bPfRNCbibrbrv5XPfdDbiciBAAZPDKZADBHoiwEO7J\/A7LOt+c7DO8aYVyzYE9A\/auW8zgti+CVDA9H0CrA+BDAi4r0oCX24E2gWL\/jZZbjmWmI97iVmPN2cKmPGePTsfMYF4AUY7YhRFbr3r3PgDqEUeJUnvQIACZgd4DD0OAVbZLwH3\/c7HbMcl4H5zva6C5mYUFggMiwAFzLDOk91AYC0B\/cu7zR856OXnvnYYARkRaJ5fpOUeGu0yArrXl\/mm09pTVXXLNX8CFDBrz4gACAyLQErX96OHuvt1G73yCLiXl3NOGetzkFM+5LKeAAXMekZEQAACEMiGgL5Ba79s1XfPJsXsEknJzD27tIaf0IF3SAFzYMBMD4HcCejll3uO5Lcg4L7Q0fZLYDo1U4G431mZ7VAEKGAORZZ5IZAhAfc6qem0buPKQztI5N+6m7WLzuk0\/7x7yPDGkm1u7YB1\/nY8\/X4JUMD0y5\/VIXBUAu7dy6XUbceaJ4FlL1r3PPPtOyt3s2XM+s6N9W9PgALm9uwYCYHiCHzve2Z6kE+ni9T1L5Auemh7I3CAiVI6wKQjmFLfMOq+32SrVWXmvkkkMX0ToIDp+wRYHwJHJODevZi7WUrdPqz5EHBfnYv7av9Yve6b7TyK+W9+0yylzcYQ1R8BCpj+2N9Y2f26yd3Mvba5123z6m7mbuZu5t70mLmbuV+3Leu53\/S437SFxd0spegtWveFLs1d125xv2l3N3M3c+\/23bTWFve61TUlXc3czdzN3Bf9Wquv7nUb15RqLaW61dXdzF3acnGvfe5m7rWuq7uuC0nJzH3Rl+au60LcF3pTc6977ovWvdZ1dTdLycxdvSu5UtxrNSWzlMyW\/ZdoSmbuZu51vK7uZu7SanE3czdzr\/vNq7uZe21xr9u4uteau5l7rXdd3bustS0lM3cz97rfvrpft7gv+u61npKZe623r+5m7rXV\/Xpb965f3Rd994XepbkvrO4Lva25LyzuC12au139AdOuM5Ttj\/9YkQu5uDhZdC4198vL5W\/3y8u73+5m7mbu7wyNJqW6427mXutdV\/frVvfr\/ei5m6UUveut+\/W+eu66mrlfb+ve9au7mbuZe7f9urW7J4byuJupiPnGN8zOz83cZV2IuEoWFjP3Zu+67n693+y5N3u17m7mXutclxOggFnO5uie73zHTB+YX\/iFxYdH\/fPzRV8fKvlTqmPlD3n27MS+\/\/3353mnVPs1p+I1rqrMUqrnUt\/d7Py8jtMc5+dmij0\/r22Kkcgnu1rNV1X1HOqnZJZS3dfDU\/Eh8kt3X8xbVfXcv\/Zrp\/Ncq8rmvxQn0RitoVZ9SVNPyeY5VlXdyq91FaNx6qutqnod9dsif9g0rqrq\/KXLrr1WlVnMm5LZ7\/zOqZ2dfd1+9VdP5uvb5a\/z8+traLxEc6jVPNJDZJPIfn5upjxCV4x8l9PO7fJJZJMvRLaU6tzOz+v1I0at\/LOZ2Xe\/+4H9\/u+fzB\/CMVat5p9MdF3IdFrrsV\/NIXG3KwYae35u8\/m0jqSq6n5VXR9\/fl6P0xxVZVZVdZzm0Lhoz8\/Nzs\/N9CJwN0tpsZ+qqvWUFmM1TnOqFTfJ+blZSjY\/k\/BpjfPzerxi3K\/PofGKkc\/e\/aqqOibsipFffelqJbpvP\/303vzlor7WrKp6rYiLcWrll8inpVKyOVPZ3M3Oz+t15Zct2vPz2h5rqJVUlWZZLinV91VVmd29W9+z771X3wdVVc+pNTTX+bnZ+XltU18in\/KoKpszVV\/2kNhT9KuqHh\/3juIVI3+71byyR4z6ijk\/r\/mJrT5jum\/t8ldV1XbFaJx7vbfzc7OUal12zVNVi75s7nVe8kV\/MrmcdM3v6dRsMlkEudv8vDSHpKrMzs\/Nfvu3T+bPA+Wq\/cgXazX70s\/Pbf65ka4YiXR3s6qqfbFHzRM+6SmZpWSW0iIntAWB0RcwDx8+NMkCSX+au5l7vX5KdaurHg7uZu5mKclS3\/S1trj+yZ+cmB6u+lDpQyJPVelqllL9AdeHIyWzlGxeLGluRbjb\/IMqXT8vVpuSWUpm7uqZuZtV1SLO\/fqcVWWWkllKZulSNColM3dp9Tjl5V73I9f4oLrX9pQWbUpm7mbuZikt9q15FJWSWUpm7mZVJYtZSmb6sx7quZulZOZulpJZSmZVZeZu5m7mXucVsWol4lJV0uo1U1q8aGVVzoqRnpKZuzQzd7OUal3XlMxSklaLe91qbEo3dc1bVWZVZVZVZu5m7mYpmbmbVVWdb1XVrXs9R1yryuyzz04vC5gP57EpmbmbpRQRN9vJ5LotJbOqsvlDt6pqX0o2vz\/c676uOoOU6ntAD+CUZK3jqsqsqmx+DopzN3Ov\/e5m7nXcn\/5p\/ZJVYah7UxHutc+9ziEls5TkMUvJzL3WdRXHGJeSWUpm7vV4+SWxfkrqmbmbude6xlZVHe9e23R117WWlMzczdzN3G1eeCtfeauqHis9JTN3aWbudVtVZlVl5m5XBUFVmVVVzU35p2SWkllVmbmbVVU9p7uZu1lVmbnb2l+TSR1SVfX4uldfU6rXczdLqbZpbYl73dc1JbOqqmPVl7jrupCqMnM3c6\/jUjKrKjN3s5QWcdLcdTVzN6uqWo9rVdVaMwcVsynZnJXOzRq\/3M1SqvcW5+ZuVlW1LaVFsOZMyayqFrauf7144V1ok8lCb2ru9X41t3vtqSqzlMzczVIyczdLyczdrKrMUrL5Z8DdLCWzqjKrKrOUFs9f93oudzN3s5RsPkZWMdBe43kmG7IgMOoCRoXLq1evTCJ9gaVsrap2yz+lzce7r4\/Vh3BVlPtNr\/tN2zKL+3WPu5n7dVtXz722utdt8+re7N3U3W\/a9mFx330W99VzdD3I\/\/Ivb45xv2lbZXG\/6U1pYXNf6Os093URm\/tTWh6bUv1Scl8es87jvi6i259St32ddTLpjvjkk4XdfaGXprl3Z7zqOeJ+fUxK1\/vqnZ\/rul4mE7PJZH3cphHuyyPdu30p1Xb3uuXaTWCoBUz3brH2QsC9l2UHu6j77bc2mZidn98cP5nctGHJk8B0mmdeh87KffMV3DePbUf+0R+ZSdr2Y\/bdr6\/W9R8d1yPG2aOAyejc3TNK5oipTCZmk8kRFxzxUs3\/Sm9imE6bPfRtCEwm20TvHsvLbHuGk8nmYyaTzWOHGVnOrihgNjyri4sLO7RMJquT+ZVfuVgdcEvvZHLLgZfDTk4ubhQfsk2nl84NfmtPit\/Xf\/FMpzcXnUxqm9aptfo6mdTtoa7t9VatM5ms8u7PJ97L7uPf+q2bZ7m\/lYc703R6uL113UPLzlD222TSXGMyMVP\/935v+3tB4yaT1RkoJj7r0ieT1fFd3ul0YdUci95yTXHL7vsue7DUuMlk+bzh2TQu4qfT0Na3mlvn0ZXnJrb1K5Qb8Yvlpn6czD\/66CN79OiRPXnyxM7Ozg4qX3753fmmdMNK1Dk9\/bF98MF3Te1\/\/den84eL+l\/\/+tncLl0+xWqMRLok7NIl8kmkN+V\/\/udb9v77378yNWM0R7Mv\/d69T+fx0j\/88LumvDRYfc1zevqZ\/du\/nc1zVl92yenlXpR3xMr25s1n9pOffN\/+4A++Nd+bfCHySzRONq374EEdJ5vmll0x0sXiX\/6lZiRbyJs3P1bYVc5tu+aaB1xewte0XZqv9iI9YkJXK4kx4Rcb5SxfUxQXIrvidQaha4xs6rdFdvljv+orRq32L11zq1WMdMWrL\/0P\/3D5PawzEyuN03yK17imyC6RTyJfxEsPUYz0aKWHyBZjpEvCpzm1D9kiJnyyySd73Afqy65xaiXyq5VNIj3uO\/XFQ+MkzVjFqN9cT32N1zjZ1Wq8YjVevr\/5m+9f3bvqy67YEI2RPfqaUzGyyRd7UV8xsilG7YMHT+Zzf3D5DJBfay87w29\/+8zkl2i8RHNonPJVX3rYpIcoB8X87\/+emdb8x388s3geKSeNVat4tcpHrdZSK7vud71Q1dcaipFdEjbF\/Pmf159h2SJeukSxkrbeXF+fcc2vONmVu1r1JRorv1qJbG8unzPbPL\/F8hvfeGjKV88nzRMSc2teiRiobfOSrRmr8bKp\/dd\/rZ+58it3sZJdfcU05fTyebpN7u1Yvbv0DtO7TGsMSShg1pymDv358+f28uXLg8vf\/\/0j++d\/vrAf\/OAj++EPzf7qry7mrezq\/+3fPp371f\/rv\/6\/plYS8YrR+JBmX39IU31J+KPVvD\/4wde77pXWAAAIf0lEQVTma8n2F3\/x0Xwd6e149f\/u7\/7PZY51vHSJctW4Op+vmfJTXppX80jUl\/1HP\/rx1fzya4xyUIx8WkN6iPqyax3Fqa+5NFYxdf9rcx6KUV8in0Sxyk\/rhF25yi6\/bBKtIXvYopVdfq3X5Bi64iTt+ZSLRHGaQzlEnGI1p\/oS7UutRGPUakwzRjb15Vcu2o9sMa\/60jW31lSMdMUrTvq6+1gxGqd4raUcNJck5pavjqvvk4iXXfGKky7RHGqbUo\/9mmlO2SNGY6VrH2o1r9qmyCd78FJffs2pVvPJr1b9sMd9J5t4aJxEsbIpTjHqKy9Jba\/zlF9zqtV4xWq8bGplb+Yf4zVHiGIVozU0JmK0F8XIL9Fc8sumdWSLvtZedYbyS7RGLR\/NOWse9TWX5ler+dX+2Z89NuWgmBCtoTWVryTGaozylk\/nrLVkk4SuOdVXjHSJYrWuYrSWbBLFyadWEjatKV0if6yvvuaIWK2h+eQPm2JCj3nk1562Fa2lsdqz5pVobs0bzwrFyKZcIk5jtF+JxrRFOSte4xQrXWPV17zSNUZ9+bfNux2vd9iaV12RbgqYDY5NRczjx4\/tGPIbv\/GRTadman\/3dz\/aaE3FTqf1GOWovqSpz2a1X\/a2KE4yndYxs1ndKk52ifQQ9SXqq5Uo19msHqe+pOnv6svWJdPp9XnaMZpXIrtaifQQ9SXNvvJTP+yzWb1G9KdTm7Oezeo2YqfTRV+22WwxbjZb6JqnLYqXzGb1HMqhGSOf+molTV19yXR6cw3Zm6J5oy9d88xm9ZrS5VMrkb5KumJmM7PZzExzT6eLeRUriflCV5xs6nfJdFrP0Y7TmBCNk652OjWbTmsOsrVFMSHLfG17s3997OP5XmezxXrKM2LUNsdKl206rfckXbbZzGw6NZtOF\/bwyS\/RvGol4VMbIntTZG\/2N9E1prmOxsjWbGezOkfZVonGSWazOj7mnU4XrOSXtOdRbJddNvmmU7PptJ5XtuZ4+dVv22VrSvjbbTPmtvpsVu8x5tY8s1mdr\/SQ2ayOU386rfUYs6xVrGQ2q+ebzerPmmwxRvouoneYDfDXqAuY+OvT+ivU0gd4vmwJAhCAAAQgMEgCoy5gdKIqXCTSEQj0TYD1IQABCEBgMwKjL2A2w0QUBCAAAQhAAAI5EaCAaZ2GfpzUlKY77E1b3\/qynJbZV+d7WG\/kFG1ztS5b09+HviynZfY+cmyuuSyvZfbm2GPpyqW9lmySTe3tuEP1u3LSWl122STy9yVd68smaeckm6RtP1a\/a23ZJO0cZJO07cfsL1u\/yy6b5Jj5Nddqr61+U9qx8jVtJekUMB2npR8phYRbhxw26WHvs1UeXTkts\/eZq9aOXNWqH5JjvstyWmaPvfTVLstrmb2PPJVLe13ZdD9IpIdfumwS6WE\/VrtszS67bMpTIv1YOTbX6VpXNuUkkR7x0mWTSA\/7sdquNWVTPhLpkYt02STSw37Mdtm6XXbZlKtE+jHz1FrL1lQ+IYqTKDZs0mUrTbIqYEqDl1O+uhFzyodcINAmUNI9uizXZfb2Xo\/dzzWvLg4l5ar8S8q3pFzFdlehgOkgqGpU0uHKzqQ8JdkltiIh5Tu2D9oKHLggcBACJX3GSsr1IIe1+6QrZ9AzV7IyqEAnBUzHoenDJCnhwJWnpIRcO1Bnawqm4io920RJDAIDIaDPmqSEz1specatIaYS5R22IbQUMK1T1CG3THRHSEAfdN0LEum5I4g8S8g1d5ZDy0\/3hO6Pg+5rD5MrR4ny3cN0TPGOgJi+UwfXUMC0jpQPTwvInrviO+QP1J5xbTWduEq2GkTwoAmU8nlTnqUdROQcba75557fLtwoYHahx1gIZEJgyA+pDRAT0kFA9wQFbQeYPZjEVaKpopWOHJcABUyLt25GffAl0sMtXTaJ9LD32SoP5SORHrlIl00iPey5tspRuUqk55Cn8lA+EumRk3TZJNLD3nerXJSTRHrkI102ifSw59IqJ+UmkR55SZdNIj3sObbKT3lKpOeUo3IKibyUY9ikh73PVnl05bTM3meuq9bOMd9lOS2zr9pfbj4KmI4T0cFK2i7ZJG17n33lI2nnIJukbe+7vywn2SV959dcX\/lImjbpskmkzyWTi3KStNORTdK299HvykM2STsf2SRt+7H6y9busssmOVZuXeu011e\/Kc0xYW\/ajqlr\/fZ6skk2tbfjDtnvykvrddllk8jfh3StLZuknY9skra9lD4FTCknRZ4QgAAEIAABCFwRoIC5QlGsQuIQgAAEIACB0RGggBndkbNhCEAAAhCAQPkEdi9gymfADiAAgcwI6A90ZpYS6UAAApkRoIDJ7EBIBwJjJ6DipeQ\/WDj282P\/mxMgcjcCFDC78WM0BCAAAQhAAAI9EKCA6QE6S0IAAt0E+Palm8thrMwKgbIJUMCUfX5kD4FsCagYUXJqJdIl0iXS14ni2rJuDH4IQGAcBChgxnHO7BICvRBQ8aE\/zyKRLpEukd5MSn3Zmzb1Q2SXrhaBAAQgQAHDPQABCByMQLvgaPc3XbiruNl0LHEQgMAwCVDADPNc2dVaAgTkRGBVgbLKl9MeyAUCEDguAQqY4\/JmNQhAYAsCFC9bwCIUAiMjQAHT04GzLAQgUBNYV6TI35R6FFcIQGDsBChgxn4HsH8IHIhA+8+7LOu37c105GtL048OAQiMjsDVhilgrlCgQAACEIAABCBQCgEKmFJOijwhAAEIQKB\/AmSQDQEKmGyOgkQgAAEIQAACENiUAAXMpqSIgwAEINA\/ATKAAATeEaCAeQeCBgIQgAAEIACBcghQwJRzVmQKgf4JkAEEIACBTAhQwGRyEKQBAQhAAAIQgMDmBChgNmdFZP8EyAACEIAABCAwJ\/D\/AQAA\/\/8WSKnlAAAABklEQVQDALPphhqPLaeCAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:7ab7036f]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]  --- A08 | Section 3: Peak detection with the Signal Processing Toolbox  [Analytics L3] ---\n","truncated":false}}
%---
%[output:3819a332]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]  Unknown 1: detected 3 peaks\n","truncated":false}}
%---
%[output:91b1389c]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    Detected m\/z values: 92.101, 118.098, 136.102\n","truncated":false}}
%---
%[output:19db3aa8]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]  Unknown 1: extracted [M+H]+ = 136.1021 Da\n","truncated":false}}
%---
%[output:76aabb84]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeydDaxdR3XvF8jIdgpSIuNnXOxm14Wg0scLEQXblJgbQEpFghLUCIh5ODeED4EodkX4LGlOqEXaWOQllJYWTOMANRGvPKmiJRU0iRFIITzRxtA2ldOmO\/VFNh+hoWrtvOK2b\/\/2ucueu73P173nY2bvv+V1Zs2aNTNrfjN773XPOb5+8n\/pjwiIgAiIgAiIgAgkRuDJpj8iIAIiIAIiIAIjEpD7rAkogZn1Dmh+ERABERABERCBkQkogRkZmTqIgAiIwOwJKAIRaDsBJTBtPwFavwiIgAiIgAgkSEAJTIKbppBFYPYEFIEIiIAIzJaAEpjZ8tfsIiACIiACIiACyyCgBGYZ0NRl9gQUgQiIgAiIQLsJKIFp9\/5r9SIgAiIgAiKQJAElMMvaNnUSAREQAREQARGYJQElMLOkr7lFQAREQAREoE0ExrhWJTBjhKmhziawZcuWs42FpZe9aDr9dxif084zVFKJc4aIlj31uNiOa5y6hQw79rB+dXPMwjaNeKcxxyzYac7pEFACMx3OmqWBBLj5Ig1c2syWJJ5m42QwzrFmdijGO7FGaxABJTAN2kwtZboEHnnkEUOmO6tmEwEREAERgIASGChIZkbAf0KkdOkVDO20hSU6gt2FeiihvZ9OH9opXajHIsRELJRIqFNHsCHD6Pj1Evq7uA91dEoEHUFH0F2oh+J2ytCOjg1xnRLB5kLdxW2UbvMSm4vbKN1WLWkLxduxoVO6UHdxG6Xb6kraXcr2xRe3ebloPv3uS53dbZTuT0k9FGwINi9dD+vYEGwu1F3cVi293cuw3W1eepvXvXR7taTdbegublMpAiEBJTAhDekzIcBNincyXKhXA8FGu9u9jg2hThsl9VCw0TaM4Lvcvr3GZ8w6wb\/Ojo22OqHN46PddS9px74SYQwfj5K6j4eODUFH0BF0\/Ciph4JtUBv++FAi6Ah9qbtQr7PT3qsN\/zqhTyjeH1\/0uraqHd866eVXtTMHNsZA99J12tBDwYYfZWhHx0Ybupeu04YeCjb8KEM7tl4S+tEPP8rQjo6NNvRQ3E6bCzZ8qLtOHaGOXSICIQElMCEN6TMhwA2q38TcvKo+1Xq\/\/tU2H4+y2raScatjeZ0x64T2Ojs22uqkro11uFT7YKcPpZlVm2vrVX\/q7hjq2Kp1bOOWfnOwrlCWM3ev\/v3mXc48YZ9wTvSwrU7HJ5Q6H7cNijscB937jaNkvFDCMXvZ8aEtjBsdG20IdUqJCIQElMCENKRHR4CbGDcvyuiCiyAguMDHZVwhMR5jI+MacxLjEGdVRpmH9YX9R+m7Et9wTtf7jec+YdnPv19bOIbr\/fxHafPxwpL+\/Th7GyW+LoyBDXGbShEICSiBCWlIHzsBvwmVAy++cEPCvljtWwzr13eQxUbGCueu1hfdGlFU11ats0hYUFbF7fRBvF71i7GeUqwhv1Hj7uffry2c0\/VR\/b3fMOUwY3PGqmN5P9oQr1f9VG83gVYkMP0OP21Iu4\/BZFfvNyA4I9RHnZE+9B3Uz\/3wdcE2qF+q7azN10k5jnVUx6Q+yrj4E0so2BiDMrSjY6MNQceGUO8noS\/+CDb6UFJ3wVYnw\/qFfYft08uvaidGbD4HOjYEW1jHhmAb1FZtr9YZB+k1Fv69hH4uvfrT3qutblx86UOb69QR6tglIhASaHwCw+FfXPBZBW1cGAj6WQ4yjI0AjF3CQbGFdXS3eYkN8bqX2FxCG3oo7kOJndIlrId6XbvbqmVdv6rPOOq95sEeis+FzXXKsM55D+u0h0Kbi9upu07Zr05bKPi7hHZ0t3uJDaHuJbpLaEMPxX0oQzs6tjqhLRR8qFOGEtrQQwn9Qj30Qfc29FDc7qW3VetVO+1u8xJbKFW7172s861r6+XXy84Yg9rqfLwPbS5uUykCIYHGJzBcAOGCpYuACJh+f40OgQiIwAgE4nRtfALTD7uSm3501CYCIiACZxPQffNsJrLMhkCrE5jZINesIiACIiACoxCQrwjUEVACU1AZ9H2AhYUFk4iBzoDOgM6AzkCKZ6B4zDXyb+sTmGGSl3e\/+922Y8cOiRjoDLTyDOja1\/0v7TNw9dVXlz+ENy2LaXUCMyh5YbPJth944AHbt2+fHTx4MGrZvXs3ISvWCeyT2E7m7KfEles\/pXhTilVsJ3N9OVeeYeXDoWEvrUxgSFx8H9Fd3FZXbt261bZt2xa1ECOxUyrW8e4VTGfFdtS9VKzj3fuQv9iKLechxXPA\/atp0ooEpvqtea9ThtK0zdV6REAEREAERKCpBFqRwDR186rresYznmG7du0yymrb8uuT6UmMqcQKgZTiVazs2GREbCfDlVHFFgqSUQgogRmFVuS+3ACuueaayKPshpdSrEScUryKlR2bjIjtZLgyqthCQTIKgegTmFEWI18REAEREAEREIF2EFAC04591ipFQAREQATaRaDxq1UC0\/gt1gJFQAREQAREoHkElMA0b0+1IhEQARGYPQFFIAITJqAEZsKANbwIiIAITIsAv3jT5fjx44Z4PfaSWJHY4yQ+4kTQZyXTOlMxz6MEJubdUWwiIALLJdC6fjxIw\/\/25GUve5m9\/vWvN8oU\/isA4kwl3hhibep\/DzDKhasEZhRa8hUBERCBSAmQwPAr41P4b0\/4FfeS5f\/3Afw3Eex1pEdxamEpgZkaak3UKgJarAjMiAC\/5p5fdy+Z3H97MGu27PGMjldU0yqBiWo7FIwIiIAItJOA\/590YdlOElr1sASUwAxLKi0\/RSsCIiACyREI\/286dJKZ5BahgKdGQAnM1FBrIhEQAREQgeUSIJlBvL\/rlAh2L9ElzScwmQSm+dy0QhEQARGImsCJEycsZqmDRwISCu\/C4IcNHUHHJhEBJTA6AyIgAiLQQAL8q6R7773XYpUjR46cRZ0ExSVsxEbigoT2Jupa0\/AElMAMz0qeIiACIpAMgU2bNtn27dujFeKzIf+QuJDEIN4FPbS77u0qm09ACUzz91grFAERaCGBc845x9atWzeiTM+f+Pptiyco+LhOkkJdIgIQUAIDBYkIiIAIiMBMCZCkVAMIbegu7ke9TnebymYTUALT7P3V6kQgKQIKVgREQASGJaAEZlhS8hMBERABERABEYiGgBKYaLZCgcyegCIQAREQARFIhYASmFR2SnGKgAiIQMMJ8CVdl0kvlXl8jlB327DlSvoOO4f86gkogannMhOrJhUBERCBthIgEeBLuS7U28pC6x6OgBKY4TjJSwREQAREYIoESGR8OpKZOvF2yrCdukudHRvtXroe1rEh2BD0ULAhoU36dAkECcx0J9ZsIiACIiACIuAESFhICFzc7iXtCHVKBF\/qlNRdqPez40e7l65T977Y0LEh6NgQdGwIdclsCCiBmQ13zSoCIiACEydwySVmMUsVAAmBC0lCtX0WdeJA+s6txpkQUAIzE+yaVAREQAREICQQa5LgCRVlGK\/02RNQAjP7PVAEIiACIrASAj373nefWcwSBk6CQBLjQj1s76fj6\/0oqeNPSd2FOnYEHTt6L3Ef\/BD3C+1uUzl9Akpgps9cM4qACIiACNQQIDFwCZuxeb2fThvivpTUXaiHgp26l1Xd67Qj1F2ou7hN5XQJKIGZLm\/NJgLNI6AViYAIiMAMCCiBmQF0TSkCIiACIiACIrAyAkpgVsZPvWdPQBGIgAiIgAi0kIASmBZuupYsAiIgArER4EuyoQwbH32G9a3zG7X\/qP51c1ZtkxizOkcT60pgVrqr6i8CIiACTSGQ52adjlmnY9bpmHU6Zp2OWadj1umYdTpmnY5Zp2PW6Zh1Omadjlmej4WAfymWUg\/1sSBt9CBKYBq9vVqcCIiACIxAIMvM7rzT7Kabhhf8s2yESYZzrSYxJDRI2NvrXtKGjqCHgs3F7dTRvXQ9rGNDsCHoVcHuErbV2WjvZfc2SsT9KKk3TVa6HiUwKyWo\/iIgAiLQJAI33jjaakb1H2300psHOAkNgl4aixfqRWFe0oaOoNOGoGNzoY6delhix4ag04agY0Oo1wltCL60U1JH0LEh6NgQdGwu1LFTd506gk2ylIASmIIHB6Uo9FcEREAERGB+3mxubjgOc3Nm8\/PD+a7Qi\/s0MmgYfJB+ft2EoN6Dvkh962hWxkHCXsyNDQnt1Xovv7BP2\/XWJzDVQ9P2A6H1i4AIiIAN865KltlQfsvEyb2Zh7h3R3dxW13pPpR17dgYm7JO6OdS1z6Kzceh9H7MTR1xGyV1hHbqCHUktGGXdAm0PoHhcHRR6FUEREAEpkcg6pnm5szm5\/uHODdnNjfX32fEVh7ULuG9Gd3tlOGw3obNdXwQbEjVTh07gu6+rlNHaEdCO\/U6wR\/Bl3ZK6i7YkNBOvSphu\/fFVvVT3az1CYwOgQiIgAiIQA2BO+6oMS6asmzs777wkA5lcabTxaA2d+zl18tOP9ooEXQX6i5uo3RbWGJH6myD7P3aq23h+G3XlcAMeQIWFhbM5dSpUyYRg7TPgPavafs35K1sNLdeScw115hl2WhjyXvsBHqdYX9WUY590ogGVAIz5Gbs3LnTduzYUcrevXvt6NGj0QmH9fjx49HFVccqpViJP6V4Fevkrs2Y2XLtD3k7G95tft4sy5b6Z5lZp7PU1vLarN4lOXbsWO39fv\/+\/eWzimcWz66mbo8SmCF3dt++fXbw4MFS5ufnbePGjdHJhg0bbP369dHFVccqpViJP6V4Fevkrs2Y2Z577rlD3s1GdKu+C1Otjzic3MdHoNf9nmeUP6927949vgkjG0kJzJAbsnXrVtu2bVspWZbZmjVropO1a9fa6tWro4urjlVKsRJ\/SvEq1sldm7Gz5XbGu0RjlWc9yxZe8QpbWLXKFtCR4CP1sc6lcU9\/VaEfV\/YZ4d5UJzyj\/HnFswvfJkpLE5gmbqXWJAIi0GYCmzZtMh5WfGTARwdjlX\/4B9uxebPt+I\/\/OP3RxFjHX\/x4XmN2v6YwiAN7zF6z520+809u8+J97bP6\/NLnVykCIiACKyXAwyz8qPsP\/\/AP7dZbb7VPf\/rT5Uff\/pHCssubbx7POIsfxVfjGHu8dfMU71AfPHbMTgv1Or8BtqnEOiAG9nqlZ2ZZ\/SPqpAQmos1QKCIgAiKwEgIkMf7RAeWFF15YfuyNvmJ57WvHN9bix\/HVmMYab90cH\/+4bXviiTNCvc5vCNvEYx0QA3u9krPShL5KYJqwi1qDCIiACLSDwMpWOTdnNjdXjpFnRTk3V+p6SZOAEpg0901Ri4AIiIAILIPAgZfeYblldpON+J9Wmv7ERkAJTGw7onhEQATiJaDIkidA8nKt3WGHTO++WOJ\/lMAkvoEKXwREQAREYDQCJC95PlofecdHQAlMfHuiiESgFwHZRUAEREAEFgkogVkEoUIEREAEREAERCAdAkpg0tmr2UeqCERABERABEQgEgJKYCLZCIUhAiIg75LztAAAEABJREFUAiIgAiIwPIGUEpjhVyVPERABERABEagh8OijNUaZkiSgBCbJbVPQIiACIiACIjAsgWb6KYFp5r5qVSIgAiIgAiLQaAJKYBq9vVqcCIiACMyeQKwR5HmskSmuYQgogRmGknxEQAREQAREQASiIqAEJqrtUDAiIALjJ6ARRUAEmkhACUwTd1VrEgEREAEREIGGE1AC0\/AN1vJmT0ARiIAIiIAIjJ+AEpjxM9WIIiACIiACkRLI80gDU1gjE1ACMzKy1DooXhEQAREQARFoHgElMM3bU61IBERABERABBpPYOIJTOMJaoEiIAIiIAIiIAJTJ6AEZurINaEIiIAIiEAMBPI8hih6xqCGAQSUwAwApGYREAEREAEREIH4CCiBiW9PFJEIiIAIzJ6AIhCByAkogYl8gxSeCIiACIiACIjA2QSUwJzNRBYREIHZE1AEIiACItCXgBKYvnjUKAIiIAIi0CQCed6k1bR7LUpg2r3\/Wn0vArKLgAiIgAhETUAJTNTbo+BEQAREQAREQATqCCiBqaMye5siEAEREAEREAER6ENACUwfOGoSAREQAREQARGIk0B9AhNnrIpKBERABERABMZGIM\/HNpQGmgEBJTAzgK4pRUAEREAEmklAq5oeASUw02OtmURABERABERABMZEQAnMmEBqGBEQARGYPQFFMAyBLBvGSz6xE1ACE\/sOKT4REAEREAEREIGzCDQ+gdmyZYshZ6180UAbslhVIQIisAIC6ioCsRPI89gjVHzDEmh0AkNi8sgjjxiCXoWCjTYEvdquugiIgAiIgAiIQJwEkklgSDCQODEqqjgIKAoREAEREIG2EEgmgeFdEoQkBmnLBmmdIiACIiACIiACZxNIJoHx0EliEJIYxO3LKcNx0PuNsbCwYC6nTp2yOpFNXHQGdAZ0BuI+A9zns4xXa+x93J9VlN2VNvM1uQSGpAUh4UDQl7s19GUMBL3fODt37rQdO3aUsnfvXjt69Gh0wmE9fvx4dHHVsUopVuJPKV7FOrlrU2zTZ8t9\/uTJJyjs8cf\/eVn3y9jPwf79+8tnFc8snl3lYuN+WVZ0ySQwJBgIyQbiq0XH7vVJlfv27bODBw+WMj8\/bxs3boxONmzYYOvXr48urjpWKcVK\/CnFq1gnd22KbfpseUY85SmrKIoE5rxl3S9jPwc8o\/x5tXv37nKtTXxJJoEhUUHqNqGXvc53ubatW7fatm3bSsmyzNasWROdrF271lavXh1dXHWsUoqV+FOKV7FO7toU2\/TZ8gxYtaqbwFByfa8Z8X4e+zngGeXPK55drLmJkkwCU\/cuS50t3CQSG3wQdG+jjo4NHUHHJhEBERABERABEYifQDIJzHJRkpggYf+wjo6E7dJFQAREYIoENJUIiMAyCESfwPDuCMLaKENR4gEViQiIgAiIgAi0j0D0CQxJCsLWUIaCTSICIrBCAuouAi0jkGUtW3BDlxt9AuPcSVxcVykCIiACIiACItBuAlEnMP5xEVvkerWkTZI0AQUvAiIgAlMhkOdTmUaTTIlA1AkM77ogsKCsE9okIiACIiACIiAC7SIQdQIzla3QJCIgAiIgAiIgAskRSCqB4eMjJxzqblMpAiIgAiIgAoMInH\/+IA+1D0Ng1j7JJDAkLHyEBDDXKalLREAEREAEREAE2kUgmQSmXdui1YqACIiACPQnsPLWRx9d+RgaYXYEkktgeNfF34mZHTbNLAIiIAIiIAIiMEsCySQwJC1h8hLqswSouUVABNpJQKsWARGYLYFkEhgwkcRQIqFOXSICIiACIiACItAeAkklMLzrUpX2bJVWKgIhAekiIAIi0G4CySQwJC6861KVdm+fVi8CIiACIiAC7SSQTALTzu2Jd9WKTAREQARSJZBlqUauuEMCSmBCGtJFQAREQAREQASSIJBMAsNHR3yM1KWqVxEQAREQAREQgTYTSCaB8eSFMpQ2b57WLgIiIAIiMDyBPB\/et7GeDVpYMgkM78DUSYP2QksRAREQAREQAREYkkAyCQzr8XdeXKeUiIAIiIAIJEMgmkCzLJpQFMgyCSSTwJC88A6MrxMdm9dVioAIiIAIiIAItIdAMglMe7ZEKxUBEZgYAQ0sAgGBPA8qUpMjoAQmuS1TwCIgAiIgAiIgAkpgdAZEYHoENJMIiIAIiMCYCCSTwITfeeG7Lwi2MXHQMCIgAiIgAiIgAgkRSCaBgSkJSyjYJCMQkKsIiIAIiIAINIRAMgkM77hUmdfZqj6qi4AIiIAIiIAINI\/ANBOY5tHTikRABERABJIjkGXJhayAawhEn8DwLgtC7JSh8HESdokIiIAIiIAINJeAVlZHIPoEhiQFIXjKULBJREAEREAEREAE2kcg+gTGt4TExXWVIiACIiAC0yOgmUQgRgLJJDDACz8+ch27RAREQAREQAQGEcjzMx5ZdkaXliaBZBIYEhbehalKmtgVtQiIwPAE5CkCIiACZxNIJoE5O3RZREAEREAERGD5BPJ8+X3Vc\/YElMDMfg8UQeQEFJ4IiIAIiEB8BJJJYPjoiI+RRkVIH6RXP9qQXu2yi4AIiIAIiIAIxEcgmQTGkwzKUPohxY\/EB0Gv+mKjDUGvtsdRVxQiIAIiIAIiIAJVAskkMCQZdVJd0HLrjL3cvuonAiIgAiIgAiIwXQIDE5jphrN0Nt4VQbBS1gltKxEfcyVjqK8IiIAIiIAIiMB0CUSdwPCuCAISyjqhbSXiY5LIrGQc9RUBERABERCBgIDUCROIOoGZ8NpHGn5hYcFcTp06ZRIx0BnQGdAZSOsM+E2ffUOnbKL4s4qSdTZVlMAMubM7d+60HTt2lLJ37147evRodMJhPX78eHRx1bFKKVbiTylexTq5azMptsUPXancD6Z1jf3whz8o7\/g\/+MEP7OTJJ0qduUeV2M\/B\/v37y2cVzyyeXeVCG\/iiBGbITd23b58dPHiwlPn5edu4cWN0smHDBlu\/fn10cdWxSilW4k8pXsU6uWtTbNNme+6555V3\/IsuOs+e8pRVtmrVqmXdL2M\/Bzyj\/Hm1e\/fucs1NfGl0AsP3W\/huC4LuG0gdHRs6go6tl2zdutW2bdtWSpZltmbNmuhk7dq1tnr16ujiqmOVUqzEn1K8kcQ61DlMKVadg8ne86ZxFkhYuMezl8961irUoc4p\/qFMI9ZwvlF1nlH+vOLZVS60gS+NTmDYLxITBN0lrKMj3qZSBERABESgmQTyvJnrauuqkkpgeKcEYbO8RJeIwFkEZBABERABEWg0gWQSGBKW8J0SdGyN3h0tTgREQAREYGIE8nxiQ2vgKRBIJoGZAotxTqGxREAEREAEREAEJkhACcwE4WpoERABERABERCBUQgM76sEZnhW8hQBERABERABEYiEQDIJTPidF777gmCLhKPCEAEREAERaAABLSEdAskkMCAlYQkFm0QEREAEREAERKB9BJJJYHjHxaV926QVi4AItIOAVikCIjAsgWQSmPCdFyUyw26v\/ERABERABESgmQSSSWBC\/J7MkMiEdukiIAIrI6DeItAGAlnWhlU2f41JJjAkLgiJTPO3SCsUAREQAREQARGoEkgmgSFhcSFxQaqLUT11AopfBERABCZH4NFHJze2Rp4+gWQSGBIWl+lj0owiIAIiIAJNInD++U1aTTvXEnUC4++4sDWuV0vaxiUaRwREQAREQAREIA0CUScw4TsurlfLNDArShEQAREQgRgJ5HmMUSUX00wCjjqBmQkRTSoCIiACIiACIhA9gWQSGD46qtKss1V9VBcBERABEWg4AS2vlQSSSWBauTtatAiIgAiIgAiIQC2B6BMY3mVBiJ4yFL4Pg10iAiIgAjMkoKlFQARmQCD6BIYkBYENZSjYJCIgAiIgAiIgAu0jEH0C41tC4uK6ShEQgYCAVBEQgaEJZNnQrnKMnEAyCQwcw4+PXMcuEQEREAEREAERaBeBZBIYEhZ\/F4YSaddWRbtaBSYCIiACSRDI8zNhZtkZXVqaBJJJYNLEq6hFQAREQAREQAQmQSD9BGYSVDSmCIiACIiACIhA1ASSS2D46IiPkxD0qOkqOBEQAREQgagJ5HnU4U00uNQHTyaBCZMVdCR1+IpfBERABERABERgeQSiTmB4l2WQLG\/Z6iUCIiACIjBbAppdBFZGIOoEhndZBsnKlq\/eIiACIiACIiACKRKIOoFJEahiFgERSIOAohQBEUibQFIJjH+cBHJ0SokIiIAIiIAIiED7CCSTwJCw8HGSbxE6Nq+rFIG0CChaERABERCBlRBIJoFZySLVVwREQAREQAREoFkElMA0az+HXo0cRUAERKCNBLKsjatu5pqVwDRzX7UqERABERABEWg0gRklMKMzDb\/zwndfEGyjj6QeIiACIiACbSeQZW0nkP76k0lgQE3CEgq2QUKig\/TzG9Ter6\/aREAEREAE0iCQ52nE2TdKNZ4mEH0CQ3LhcjrqRQX7olpb0O4JD3qdUy97na9sIiACIiACzSKQ581aT5tWE3UCQ3LhCQgldTaHEsFGXSICIiACIjAVAppEBKIhEHUCU0fJExclL3V0ZBMBERABERCBdhBILoEZZ+LiyVA7tlqrFIEGENASREAERGCRQHIJzGLcUy8WFhbM5dSpUyYRA50BnQGdgbTOAA8O3zN0xOtNKv1ZRckamyqtT2B4F4bN9RK9Tnbu3Gk7duwoZe\/evXb06NHohMN6\/Pjx6OKqY5VSrMS\/GK\/Yjvncp8RV52Cy97xpnAWSlJ\/85FR5HR87dqy81T\/++D+XdfZ3WJlGrMPGUue3f\/\/+8lnFM4tnV7nQBr5En8CQWLjA33UvsS1X+DgKob+X6HWyb98+O3jwYCnz8\/O2cePG6GTDhg22fv366OKqY5VSrMSfUryKdXLXptimzXbVqlW2du2a8h553nnnGX\/OPfe8ss51PqzEfg54Rvnzavfu3SyzkRJ1AkNSMUj67Qp9PdFBd19srg9bbt261bZt21ZKlmW2Zs2a6cuAOdeuXWurV6+OLq46VinFSvwpxatYJ3dtim3abP1+zzWNUCepQR9FYj8HPKP8ecWzi3U2UaJOYMYBnMQFCccaVA99pYuACIjATAnkuVmnY9bpmHU6Zp2OWadj1umYdTpmnY5Zp2PW6Zh1OmadjlmnY5bnMw1bk4vApAmMksBMOhaNLwIiIAIiUCVQvONrd95pdtNNwwv+9KuOpboJS3MOgRKY5uylViICItBUAjfeONrKRvUfbfRGeE83kWkEsugWoQQmui1RQCIgAiJQITA\/bzY3VzH2qM7Nmc3P92hstznP273+pq1eCUzTdlTrEQERaCaBYd5VyTKzGr9mAhnPqvJ8PONolOkTUAIzfeaaUQREQARGJzA3ZzY\/37\/f3JzZ3Fx\/H7WKQEMIKIFpyEZqGSIQLwFFNjYCd9zRe6gs07svvemopYEElMA0cFO1JBEQgQYT6JXEXAI49DAAABAASURBVHONWZY1eOFamggsJaAEZikP1RpIQEsSgUYRmJ83y7KlS8oys05nqU01EWg4ASUwDd9gLU8ERKCBBKrvwlTrDVyyliQCVQJKYKpExl7XgCIgAiIwZgJzc5Znc+WgZTk3V+p6EYE2EVAC06bd1lpFQAQaQ+Cm7A7LLbObbMRfcmf6A4Es41USNYEBwSmBGQBIzSIgAiIQIwGSl2vtDjuQ692XGPdHMU2egBKYyTPWDCIgAiIwEQKHTMmLjfjn\/POXdnj00aX1oCY1cgJKYCLfIIUnAiIgAiIgAiJwNgElMGczkUUEREAEZk9gQAR5fsYhz8\/o0uoJ5Hm9XdZ0CSiBSXfvFLkIiIAIiIAItJaAEpjWbr0WLgJ9CahRBERABKImoAQm6u1RcCIgAiIgAiIgAnUElMDUUZFt9gQUgQiIwNAE8nxoVzmKQGMIKIFpzFZqISIgAm0ikOdtWq3WKgJnE1ACczYTLBIREAERiJ5AlnVDzPNuqVcRaBMBJTBt2m2tVQREQARE4DSBLDutShkbgekNpARmeqw1kwiIgAiMlUCWjXU4DSYCSRFQApPUdilYERABETDLc1HoRWCQPcsGeag9FQJKYFLZKcUpAiIgAiIwdgJ5PvYhNeCUCCiBmRJoTSMCItAGAtNdY5ZNd76UZ8vzlKNX7HUElMDUUZFNBERABCImkOfd4M4\/v1vmebfUqwi0iYASmDbtttbaeAJaoAiIgAi0hYASmLbstNYpAiLQOAJZ1rglaUEiMDQBJTBDo5LjYALyEAERmAaBPJ\/GLM2fI8vM8rz562zqCpXANHVntS4REIHGE8iyxi9RCxSBngQalcD0XKUaREAERKDBBB59tMGLG\/PSsmzMA2q4mRFQAjMz9JpYBERABERglgSybJazRzV3ksEogUly2xS0CIiACIjAKATyvN47z+vtssZPQAlM\/HukCEVABERgCYE871azzCzLunrSrwpeBJZBQAnMMqCpiwiIgAiIgAiIwGwJND6B2bJliyG9MNOG9GqXXQREoPEEkl9gnie\/BC1ABEYm0OgEhsTkkUceMQS9SgcbbQh6tV11ERABERABERCBOAk0OoGJE7miEoEKAVVFYJkEsmyZHdVNBBpAoNUJDO+8NGAPtQQREIGWEQh\/70uWtWzxK1xulp0ZwP8zzDMWaSkRaHUCk9JGTTBWDS0CIpA4gTxPfAFTCD\/PpzCJppgqASUwBW6+\/zLo3ZiFhQVzOXXqlEnEQGdAZ2BWZ6C4bdmmTV3+6LOKI6V54YSEMVNH\/v7vuyzDtpR1f1ZRsr6myuwTmBmTHSZ5IcSdO3fajh07Stm7d68dPXo0OuGwHj9+PLq46lilFCvxpxSvYp3ctRkL24ceeoLbUnmtnzx5RuesusQSq8czqJx0vI8\/\/s8ls2PHjpXciKfOhn2QTDrWQfMPat+\/f3\/5rOKZxbOrXHgDX1qdwAybvLDv+\/bts4MHD5YyPz9vGzdujE42bNhg69evjy6uOlYpxUr8KcWrWCd3bcbC9ilPWWWrVq0qr\/VQ56y6xBKrxzOonHS8T33q07iVL7lH1tkGxUn7pGNljmGklw\/PKH9e7d69u1x3E18ancDwsRBJCoLuG0g91Kkjbqsrt27datu2bSslyzJbs2ZNdLJ27VpbvXp1dHHVsUopVuJPKV7FOrlrMxa2JC\/cpzibz3rWKstzO+u6jyVWYhxGJh1vyMzjqbN5W79y0rH2m3uYNp5R\/rzi2cVZaaI0OoFhw0hcEHQXr1OG4u0qRaAxBPLcrNMx63TMOh2zTses0zHrdMw6HbNOx6zTMet0zDods07HrNMxy\/PGINBCJkUg\/XGLn0XTX0SLV9D4BKbFe6uli4AZd+g77zS76abhBX\/6iZ8INJBA3dHO8wYutAVLUgLTgk3WEltO4MYbRwMwqv9oo4\/Nu+0D1T2I286k3\/rD353Tz09t6RBQApPOXilSEVgegfl5s7m54frOzZnNzw\/nK6+ZEcjzM1P7L2PL8zM2acMRyLKuX553S72mRUAJTFr7pWijIZBYIMO8q5JlZsP4JbZ0hSsCItBMAkpgmrmvWpUILCUwN2c2P7\/UVq3NzZnNzVWtqouACIhAlASUwES5LYODkocIjEzgjjt6d8kyvfvSm45aREAEIiSgBCbCTVFIIjAxAr2SmGuuMcuyiU2rgcdLIM\/Nsqw7ZpZ1S70OJpBlS32ybGldtbQILDOBSWuRilYERGCRwPy8WZYtVhaLLDPrdBYrKlIlkOepRj6duPO89zx53rtNLfESUAIT794oMhGYDIHKuzD5jX0+WppMBBp1DAT8Xx+NYajWDpFlM1i6phwbASUwY0OpgUQgEQJzc5Znc2Wwh2zOENOfZAjkeTKhJhOofkdMMlu1JFAlMEtwqCIC7SBwrd1huWV2k92o\/zXA0v6TZd3487xbDnhVcw2Bo0eP2pEjR2paZIqZgBKYmHdHsYnAhAiQvByYu8MOWfedGNOfZAjkeTfULOuWel0ZgSwzu+eezXbVVetWNpB6T52AEpipI9eEIjB7Anlu9lXrJi9Tffvc9EcE4iLwvOc9Vgb0ne8ogSlBJPSiBCahzVKoIjAOAnneHeWlL+2WehWBthDIsrNXum7dmcTloYdOnO0gS7QElMBEuzUKbAIENKQINIZAlnWXkmXdUq\/LI\/COdzxm\/+2\/dROXBx44Z3mDqNdMCCiBmQl2TSoCsyOQ5925s8wsy7q6XtMnkOfpr2GSK8jz+tFf8IJ1tmfP4bLx5MluIlNW9BI9ASUw09wizSUCERHIsoiCUShDE8jzoV3lOCSBq6\/ePqSn3GIioAQmpt1QLCIwBQLhT5lZZnbgwBQm1RQikACBPE8gyJaGWLdsJTB1VGQTgQYTCD\/nz7IGL7QlS8uy7kLDxLRr0euwBLKs65nn3VKvaRBQApPGPilKERg7gRe96IT5r6PP87EPrwGnTOD739cXUPshz3OzLOvn0a9NbTESUAIT464oJhGYIAH93pcJwp3C0HnenSTLuiWvWcarZCUEsszsm99UErgShtPuqwRm2sQ1nwhEQuCcc3SzjmQrBoYxjEOeD+PVbh9\/x7GOAv+U+sQJ\/SukOjax2pTAxLoziksEpkAgy6YwiaaYCIEsm8iwjRw0zwcv67nPPcf4GE5JzGBWsXgogYllJxSHCEyRQJYtnSzPl9aX1lSLiUDdR4BZFlOEacdCEpP2CtoTvRKY9uy1VioCJYE8L4vyJcvKwvK8W+o1fgJ5bpZlZ8eZ52fbZBmeAF9qxzvPeZWkQEAJTAq71PIYtfzJEciyyY2tkadHIMvM8nx68zVxprVr9Z2w1PZVCUxqO6Z4RWCMBLKsO1ied0u9ikCTCWTZ4NXl+WAfecRBQAnMwH2Qgwg0hwBfUPzbvz1x1kcQdd+raM6qm7WSPDfLsvo1sb\/1Le225vng9WdZ1+erX+2Weo2fgBKY+PdIEYrAWAnoS4pjxRnFYC99aTcM7W2Xw3Je\/Tswy+mrPj0ITNisBGbCgDW8CMREwN9pybKYolIswxLIc7M8N8uy+h55Xm9vu9X\/m4Us602C34uUZWZ6F6s3o9halMDEtiOKRwQmSOB73+t+UTH8hV5Zppv2BJFPZOhw\/yYyQTMGPb0K\/\/+\/NmwY\/Ivq9C7WaWzRK0pgot8iBSgC4yPw0EPdG\/jWrd3SR37ooZOuqoyYQK93ErKsG3Sed0u91hMY9C+Nsswsz+v7yhofASUw8e2JIhKBiRHI8+7QWdYteZ2bM\/ve99aiSsZJYAJj+TtoExi60UM+9thj5fqyrCx6vvDfCeS52UOLiX5PRzVEQUAJTBTboCBEYDoEDh3qzvPzP9\/9KKlbs\/JXqOum7TTiLRcWjpbBZVlZ6GVIAt\/85nAJ+txcd8AvfOExfRemiyLqVyUwUW+PgpsUgTxv\/Pc+zkJ3990n7JvfPOesL4D6v7645ZalSc1ZA0zBoC9Q9of8xS+uq3XIsq6ZPe5qenUCeW61597bw\/Lyy7vv1Hz+8+fY\/fffb1\/+8hHzd29CP+lxEFACE8c+lFFwwSAPPvigHTlypLyA7rnnHqP+J3\/yoH32s0ft618\/auhHjx4t29ER\/I4dO2Y\/+clPyrG8fzgeDTwgaEPQGef22x+0N73paDk+\/rR94ANHynnREezEgU75uc\/dX87Pxe3jcLHTRowf+chjZTvj44OdEl\/a\/uqv\/soef\/xxQip\/0mFcXwdr8fnoh1BnLIT+bqN873tPGDbGYB18vwMba2Asxv3EJ46UTPFB9u49au9852PlGr\/1rccMXyRcF3PSnzn\/7u\/+zr773e\/avfc+Uq6LdfCOBeOw3ksusXIM6sTEnHxhkDrtlNiYm3EZEz\/qCDp2GBEPNvq5nTZiwX7ggBnj4evttCGs88ABM9gyB0If\/L72tYWS98tf3v0pvqwUL9y0eev8S186YcTMPjJ30WTOkfl9rJtvvt\/gxLgILPBlDvywIdSJEWFMYnPGtH\/84yeKs\/xjupYCz1tv7e4J83PeYXHggBlzsz7Gd6E\/D2zaGA87c\/LTMzbq9GF+SuoI+8B5YW0eO\/6MwbrwhS++6IxJH8pHHnmkZOtj0gc7fvijU7r4uNRZJPO5DR2BDbGwZvwYEx90hDX6uA89dNLYK086GRPJMl756ONkeY+A2+\/+7r9Znuf213\/91+U5Zy7WgbAPrCGchzUwDzYEHR6wwJ9Y4EZ8jE\/pY6DTTsn46IznddaIL+P5WOwvYzMPwj3h+9\/\/vnEfYzX4cz3jwz2KmBgPYS2U9MOOL3NyxiipY0cOH36Q4YxzXip9XjZv3ly2fuc762znzu126aUXlNcaa\/G5WDuxwpbz4HFQsiZKfCkRYqCOoCPwYKJie8r7CTEjnGnaEeqswwV\/yVICrU9gtmzZYshSLLOpPVR87nrokBk\/CXc6ZocOdX9yoH7llc+3N7xhs3U6Zug33WR2ww2b7Hd+Z11Zv\/nmC+zXf\/0n9va3r7W77jpmXGS0Hzpk9pd\/+Vhp5+G0d++CPec5F5T1u+6636691mzPnufbpz61uZz3859fW87BeFy8V121zi6+eJO9+MXdi5n6rl2by4v7rW+9wLgoGefw4cNlPBdd9Pyy\/\/XXE9eFhp0LcGFhwbi5\/OzPml1ftNH3mmt+xvbt+7\/FQ\/KkMe5b3nKB\/dqvdWMhdvrceacZY+L\/3veeLJKshbI\/seHD2g4c6I7Jg4t18C7DoUNmrIE6jOjPHC7Y+WmWOXhw4Itw07ryygvLmxb9GIubEH5Hjvy\/8obGvNxcfvVXHyvWvNlIDA4dsoLhprIOH\/aIf83AT3KdDnu1udwnZwl39rXTsfKBc\/fdJw323MB+8RfXGeXFF2+27lgXlvtMzMTCQ\/6GGzaXPL0dbidPnrSPfWydve1ta+zee\/\/D3vzmVSVbxoI56+Nkv+pV3Z8y0RH++eiGDSfLj5GIGd9f+ZV1xvqIkX43FGd4aeJDAAAQAElEQVSNvWSsD3xge7n\/t9yy9vQ54hww96FD3fUQJ8zgxAONMdkDxoIx5\/Ttbz\/HXve6DcaD4Ktf\/ar95m8ulPzYb+bnvHPOYXXZZefYK17x8qJ9kzEOQn\/OxFe+cqQ8o+wX54I9xo4PfYj5T\/90XcmXdXDOiIe1wZKHIeeImIgNuaHgyzkgXvaGOnHt3bvK\/vzPnyiTAv5JeqdjJXPYc\/0yP3EcOmTlNcP4nC9i4WHMtcJ6iAk2t99+2A4c6F7z7PcNBedOx4x+VxbnkPorX3lOee44H+wXe0VZFZIaHryMwxlija973dbyekFnPtZ+Q7E21kViACfi5frmfN1ZXG\/MjaA7C\/yJh3GInQf1xcV94bWvPVHGio31cw1y9hkT9p2OGXPCBV\/G87HYX2JhH5iL\/vfe+5\/lePwQQnzEhM+ePc83GHc6Zp2OFfe4+8sfSIiHNbA25oQzayEOzittzA8rxqQcJH59cC3ge9ttzy\/POzFy1l75yrXl3n7yk88s77OdTnf\/YMCaOH\/4EgN7Twysn\/MDV4Q6PIiJmFk7+8uZ5nwwDzbWxfXD9UQskqUEWp3AkLiQQSPoS9FMv8aFwsPhc5+7oPgJ94LiJ\/rtpVD3aO65Z3OpcmGjIxgo8aN817vWFUnJhYbOeIyLzgXJzcP93\/\/+7aUPdYSbH76MQx1\/bJRhHRt1Sm5I1133cnvVqy4v36bFzlyU9MPOg444EGy00RfBxoMPnTZK5meM6657mRGP+2PHnzq+XZ+Xlw9ebN6GTuJBSR\/80BnbhTpj3HbbhfbhD19A9bR07c8\/vQckB\/hdV6wTJ8aAo4\/r89LP2ykRvhzrftTdBxuxIYzLGKyVmzV+6JTMRR\/8EPwYkzZ0b6eENSVt11\/\/i+Xe0oexmA87sm7dOorTQv0FLzhjYwzmZF\/cif4wYCy3+Rkkfh7y1PHhXF1X7J0Ldcb0fpRh\/WUvu8RIBr7\/\/TPfU2B+\/EgyKd2fONARtzM+\/qyVEju6+8CUuBH6uw9+tG3bdrJIjDaXvLB5OyX+zpk2xmWN7D\/zUmfdrJU6fbDhgz9zYicW\/KgzJiXXDmPjjy9CG3XaGYs6dnRsjLN27RlOtLk897nnuHq6pB9jICQU1BkDB8ZjLoQ6JbZQsLvQF50vEuNDnXHRkeuK68PXzVj4UuKHji8l4jZ0fLw\/PNC5filpd+E+gi\/iczEmdealdF\/O7nXFGcTmc23a1L13uk+v8j3vOWHPe97SJJ8xiOe6Yo3o9GXsPXsuLO8T6LRjhy86a8GfNu+DHcGPH26w44\/fwYPd+xA2fNyGzlmhj2QpgaYmMEtXmUAtz804yOMIlQsA8bF6jRv6uO+o5TBjcOPuFUO\/+YYZu1\/\/Ydq4AQ6ah9jx8\/HwD+turyvxrbMv10YsKxmTj49e8pKzb+T+m1z7xdVvzdys6UtsdUJbKPiEdR7y\/cYPfat6daxq+6A6TJFBft7OfMRKGdqq9bDN9XCe0N\/bhymzzIx3zYbxnYQPD+Re4y53Tb3GC+3cR8I6e+D1UMcG5zCWuo\/d8KsTro8woa\/zcVs4h9uWW\/pYxI4wDqzRs4yapEpACUyVyIzqJ0+eMB4u\/aYf1B725YIN6\/30UXzDcXr162UP+1Z1f9u2avc6Y374w\/eXn\/+7ra7Er84+jG0lfevGZzykrm0cNh+bkp8YKQeN2+nUe7zmNSeKd+263xWo95is1W\/e\/Wapri+sh3rdGIPa6\/oMY+s1Lnb2pG4M2hBvQ0e83q\/E70UvOtnPZdltjO2d0RGvL6dk\/dUxqA+61gfNxbjuwz2RMb0+rvJDHzpaXg\/MNez4xFKd3\/t66e2M6\/qgkr7XXbf0e2uD+qysPZ3eSmCG3Cs+z5+kPO1pP7L3v\/9ImcRwYAmL8lOfuseuvvpIKbSj33LL\/y7f4uQiwAffULiQ9uw5XHw00n3g0we\/PXseXJIAYKPtU5+6d8m8jEVbOD598UWwMwf9rr\/+z4yLC3\/6IatWfdd27bq3jBk\/bLTT9y\/+4p4yduqMSblq1YLxti06vi74o2Pnc\/9nPvPh4rPoLqOLLjpcrs\/bvdxTrPuLX\/zTcj3MTayMg06JHzbGRKekjZIvp9IXwRebl+gIfemH0I8Soc2FOnLRRd8uPgI8Uq6XOn0R\/Oi7p9gP7NQpQ8GPubGh4+OCnXMBfy9J7qjjy9j0Y3zX6QuzVcXe1J3jH\/3oRzY\/\/6QyVvowByX9GMuF8V3vVdKHeGhHp6Qf46Fjo47OPNTRQ8HG2igR+u4p9nZPwQx7t7y3jJf2PUUbYyG0408MlLTfdtvh8jyic2bx21OM5XP+9E8\/bPSjPYwNG7740YZ+6aXfKK8j\/HbuPHL6HNLm4nbmx8ZcCHXaEB+T2Ng75sKHuOlD+223PVg+SOnH\/Pj90i89bHV7uKdgQB\/iwt8FW3iNup05fE50xv2DPzhib33rN+zrX\/9u8fHt4XJu+tO+J+DFGNiJyUt80BHsrIN4KelLH64xkgPaEfpQ0gdxnTWgI\/RlDNrxZxx02l7+8oUixsNUS8GGQonQl7F27brPOON13Ops+L7mNSfLvaW\/j+klYxMH4u3sKXV8XLyNOLF5vxe\/+OHyDFHnfkOctNOfPthZKyXjbt36RO2e18VetTFuU0UJzICd3bRpk23durV4cO60HTt2TFT2799vl132x8YNlhsLF\/u3vvV\/7Ic\/fIedd97tRvvP\/dxnLM8P2b\/+6wvt8cdfbRs37rT3ve8P7NLipop88IM3lGPwsD9x4ktl2y\/\/8jeKm\/O9xgP1yitvL\/R7yjn27ftje+EL\/8z+6I\/+yNavf09pY15uFvQhjje+8TO2ffsnyr7Y8L\/44t+w5zznt+yBBx4oLqrP2r\/923sKPkfKC5L2F73oz+xrX3uTESt+z3nOzfbv\/\/7Jss4a6E8cT33qF8p1UX7oQ9fZW95ycynMy5z0v+qq60vbtdd+2u6+++5yXG5Ge4qb9be\/\/dEy5vPPv8\/w+4VfeIfdd9+N9vDDD5cxMwZzERP+MLys4MtYfmNlLmyw4OHOcWAefImHNVPu2PEbdmXBjhsMD7s9e3iwHDaSyYuKZIpxEMa5885PM4z9y798277xjd8uY8QGV\/dhTta9q0j0YLx5846yD2MRN0LctNPHhfE5D5wL9u0f\/\/FQ2Y+9oI4fYxPniRN3l2fh3HNvL2N4wxvuLfap9zl+9atffZob7Inh8sv\/uHzwX10k0dxYiY\/zxrqZh\/jwu\/LK28qkFTvn9kRx9tas+Ya9+MWfKM8gzHcVDxEYwJQ+u4q1n1eca+ZAX1UksuwjAnPWyHqQXUVfzjTn6Ctf2V+eJ\/b54uIsEg9tjMt49OPcEcMLX\/glg+9HPvKr5fnD9\/Dh2+2\/\/uvGcgzm4vy84hVHbe\/eNxfn6N3FA5G9fdAYj7EodxWxsi70I0d22k\/91H+3ZzzjamMPmZv9pQ1hbH9g7SrihiXX3s\/8zH0Fo\/vKPqzjouLcrF37QJEsfLZ8uDIXPoxHHxh85jNvKv3hxTo++tGP9txD9u8XimvgyU++rryeuaa5J+wqYv+nf7quvGaJFzaXFdcB5+vHP\/52kewvGGt68MFX22\/91i\/bl7+80y699NIyLuIhDtbkOuPRnzXvKK6LW2\/9X+bn8o1v\/HR51piDWLmW2AfWv6tgcdddv21vetObylie9rQvlPcf9nfPngeN\/ecsEBfrvbK43hBYMgZnCy5\/8zfvMc40bQsLn7VPfvL15d4+p7jPECt+xIOw3iuuuK28T41y\/4bl61\/\/envnO99Z3qN2FQwZj1g5L8yzq1gPHP7zP28s94hzuae4LxE\/HFgP5w9\/5H3FfZr7Dj4\/\/vHtxbPkN0rhuj1RXKt7CgaMxxzMxTj0gfulxX6MEn\/ou3PnzvIZxrOsvFk06OXJDVrLRJbCpu\/bt88OHjw4cdm9e3fxANluF1+82Z773J8q5Q1veIN96EMfMkraL7vsslInns9\/\/hb7\/d9\/n11xxYXlN\/M7HSseWJeVY1xwwQVL9Kc\/\/emG7dprLynH5V95UN++fbvtLuZFfN6rrnq6ve1t55T+VxRj33rr\/yh19ycWhFh2L\/Z97WufKG5437WPfnSdvfe920pWtON34MAlRfKxtYwHf2zEQbu3sUbq2ImNOam\/611Xlf08zo997GOnY2Es\/oUBc+L34Q+\/pWSFL30R5qLO+tE\/+MFNJR\/ql1zypJI17awNwY4fQn9slIx\/bcGOdfKvCyjxhdnv\/d7Jchx0\/JH77\/+GsQZipI7gT4kwJ+PC+YqCMXvJv2ZiLPoxFz6048\/YCDqsiG93wZ4xGJeSOu3027v3u+Zj3H331jI+7JybfkIfxnJ53\/u2FzfxH9lNNz3JPvGJh8tzcUURL7HAkviIlz1Hx87Zpf9991l5FvBnbmK75JInlWNcf\/1VZck63vzmC0qd9cMZoT9tjIfQF8G2u1g3JWN6SRtC3YUxrihiRTg31OkDv92LYzDXXXetLeeHC32Jn\/318ShZG3Z0\/BDGYUxsoTA2e4Jgdx\/m9jrzsNfMjY6dMvS5tjhvHjdjXFGshTmZu5fs3\/8\/y3vC7mJ9COyInX633PJK+8pXnlneP5jHhTiZpzqmx0McjIU\/OuOhEzP8Lr\/88vKaZA72kuuXuagzBrHji2BjLto\/+9lnl9ciMcKb\/ac\/1zPzuBAfY+BHyRicadoZn7gZi3sJ7fh5fNQR4sdvOcIaWTPxszbiY0zqzANzuDIHsdLOOljPFcWesceUCO3I7mJ\/GBdBZy0wYDzGRdBdlhN32IdnmDXwjxKYITaVJGbbtm3WFnn2s5+9rLUut99KuM5izpXE26\/vS16yaVnc+4250jbn6+VKx\/P+4x7Px1152Z7rfFysYtzLGGMaF+\/ljMMzzBr4p9UJjP\/z6S1bthh6A\/dXSxIBERABERCBRhJodQLDjpK4IOgSEZg1Ac0vAiIgAiIwHIHWJzDDYZKXCIiACIiACIhATASUwFR2g4+TQgmb3R7aZq33iqmXvX+8k231mLwMZ6uzhe2z0HvF1Ms+ixjDOXvF1cse9p2WTizVubAhw9qrfpOq18XEXHV2bAjts5K6+bEh1ZiwIVX7tOp1c2NDqjFgQ6r2adZ7zV9nx4ZMM75wrurc1EOp+tIW2lLSlcDU7BYfKbl4M5vsNnS3z7IkjrqYetlnGStze6yU1F1ijLdXTL3svpZZlb3i6mWfRZzEUp0XG+cBQfd2dGwIutunVfaas86OjTgR9GnFGM5TNy82YkLQ3R8dG4Lu9mmVdXNiIx4E3WNBx4agu32aZa956+zYiBVBn2aczNVrTuJxwQ\/B123o2FKTqBKY1ODFFC8HMaZ4FIsIVAmkdEZ7xdrLXl3rtOuxxlXHIaVYiT+leFOKFbYrFSUwNQTJRpGapuhMxIlEF1ifgIi3bRdaHxxqEoGJEEjpGksp1ols1soH7TsC91ykr1OCjUpgajaNiwlJMYlS\/QAAA6JJREFUYcOJE0kh1hrU0ZqcKVzRow1UgYlAQwhwrSEpXG+pxOlHA6YIcbutCaUSmMousskVk6otJMCFzllA0GNH4HGmEGvsLJsWH2eC8zHRdY1hcGJEiHcMw2mIRQIwXVQbVyiBqWypLp4KkDFX4dvkC2rMuEYaDq7ISJ3k3GgCqVxvxJnaRnjMXsYaf+zxrYSbEpiV0FNfEYiEQJNvUkMglksNAc6EEtoaMGMwwRVhKC\/RJdMloASmwpvDyIWPoHszOjYE3e2zLImDeBB0jwUdG4Lu9lhLYiRWBD2GOImDeBB0jwkdG4Lu9lmXxEJMCLrHg44NQXd7LCUxERuC7nGhY0PQ3R5jSXzEiaDHFCMxuXhcxOg2dLfPsiSOuph62WcZa7+5Y4y3V0y97P3WF1ubEpiaHWFjkWoTNqRqn2WdeJBqDNiQqn3W9V4xYUdmHV84P\/EgoQ0dG4JeSiQvxIRUw8GGVO2zqNfFgQ2pxoMNqdqnVe81d50dGzKt2Ormqc5PPZSwj9tD2zR15q\/Ohw0Z1l71m2S9Li7mq7NjQ2ifhdTNjQ2pxoMNqdpTqSuBSWWnFKcIiIAIiIAIiMBpAkpgTqNIVlHgIiACIiACItA6AkpgWrflWrAIiIAIiIAIpE9g5QlM+gy0AhEQgcgI8IXOyEJSOCIgApERUAIT2YYoHBFoOwGSl5S\/WNj2\/dP6hycgz5URUAKzMn7qLQIiIAIiIAIiMAMCSmBmAF1TioAI1BPQuy\/1XCZj1agikDYBJTBp75+iF4FoCZCMEBwlgo6gI+iDBL+qDOqjdhEQgXYQUALTjn3WKkVgJgRIPvg+C4KOoCPoYVDUsYc26i7Y0SklIiACIqAERmdABERgYgSqCUe1PuzEdcnNsH3lJwIi0EwCSmCaua9a1UACcoiJQL8EpV9bTGtQLCIgAtMloARmurw1mwiIwAgElLyMAEuuItAyAkpgZrThmlYERKBLYFCSQnso3V56FQERaDsBJTBtPwFavwhMiED1+y696lV7GA5tVQnbpYuACLSOwOkFK4E5jUKKCIiACIiACIhAKgSUwKSyU4pTBERABERg9gQUQTQElMBEsxUKRAREQAREQAREYFgCSmCGJSU\/ERABEZg9AUUgAiKwSEAJzCIIFSIgAiIgAiIgAukQUAKTzl4pUhGYPQFFIAIiIAKREFACE8lGKAwREAEREAEREIHhCSiBGZ6VPGdPQBGIgAiIgAiIQEng\/wMAAP\/\/bPu5\/AAAAAZJREFUAwCRlqbOzoHdNQAAAABJRU5ErkJggg==","height":337,"width":560}}
%---
%[output:37787ab6]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]  --- A08 | Section 4: Exact-mass database search  [Analytics L3] ---\n","truncated":false}}
%---
%[output:87a3bed7]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]  Unknown 1 (high-resolution [M+H]+ = 136.1122, neutral = 135.1049 Da):\n","truncated":false}}
%---
%[output:7188b7e8]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    Low resolution (+-0.50 Da): 1 candidates\n","truncated":false}}
%---
%[output:2f028e0a]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    High resolution (5.0 ppm): 1 candidates\n","truncated":false}}
%---
%[output:3bd3b905]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]  Unknown 2 (high-resolution [M+H]+ = 331.0150, neutral = 330.0077 Da):\n","truncated":false}}
%---
%[output:6ac4efe0]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    Low resolution (+-0.50 Da): 1 candidates\n","truncated":false}}
%---
%[output:77f92773]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    High resolution (5.0 ppm): 1 candidates\n","truncated":false}}
%---
%[output:53cf25ec]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]  Unknown 3 (high-resolution [M+H]+ = 286.1441, neutral = 285.1369 Da):\n","truncated":false}}
%---
%[output:4a4b6b3e]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    Low resolution (+-0.50 Da): 2 candidates\n","truncated":false}}
%---
%[output:4882e830]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    High resolution (5.0 ppm): 1 candidates\n","truncated":false}}
%---
%[output:2bd8818f]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]  Unknown 4 (high-resolution [M+H]+ = 288.1742, neutral = 287.1669 Da):\n","truncated":false}}
%---
%[output:578c4f8e]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    Low resolution (+-0.50 Da): 1 candidates\n","truncated":false}}
%---
%[output:709f921a]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    High resolution (5.0 ppm): 1 candidates\n","truncated":false}}
%---
%[output:1eb62707]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]  Unknown 5 (high-resolution [M+H]+ = 195.0878, neutral = 194.0805 Da):\n","truncated":false}}
%---
%[output:59b44f39]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    Low resolution (+-0.50 Da): 2 candidates\n","truncated":false}}
%---
%[output:925e52a6]
%   data: {"dataType":"text","outputData":{"text":"[15:29:28][INFO]    High resolution (5.0 ppm): 1 candidates\n","truncated":false}}
%---
%[output:31c81f0d]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeydsW8syXWvGwsDJAHbYECCIrAGiBtYygToBWQgMFD0MuFBUCDKWBHKBQbGyrnAyIT1\/gFCeNqAwfsTHDsRpERwpuAmJN7lwjacCItdg8Azv7l7VqXZnpnu6e7pqu5vcX+3Tp2qOlX1Vc302Zl7eT\/4\/\/4nAQlIQAISkIAECiPwQeV\/EpCABCQgAQm0JGD3sQmYwIx9As4vAQlIQAISkEBrAiYwrZE5QAISkMD4BFyBBOZOwARm7jfA\/UtAAhKQgAQKJGACU+ChuWQJjE\/AFUhAAhIYl4AJzLj8nV0CEpCABCQggS0ImMBsAc0h4xNwBRKQgAQkMG8CJjDzPn93LwEJSEACEiiSgAnMVsfmIAlIQAISkIAExiRgAjMmfeeWgAQkIAEJzIlAj3s1gekRZmmh3rx5U6Xqe\/3EjpipHT7KVX7actBQ6xsqbjAbOn7MM3TZZR9dxg6xr03r6do+xJrbxNy0\/nWxuoyti7spXtqOvay6mPryI2ACk9+Z7GRFvGDfvn1bpcK3k8lbTpLruppuo\/T1N93nmP1kPCb9dnPv6qxWzLP4n7ZYMX3S98Cw8Ucfy3wJmMDkezaDrYwXJy\/U5Qnw0bbs76NO7D7iTCVGHzyGOisZj0Ogjzsxzsq7zzrnvXenN98IJjDzPfvanccbCQ\/HVNEZHzZliHoofJTho0zr2CHaUNSjxIeoRxl2WseH8NUp2ihR9MFOFX7KOj8+2lKlPuxU0Q8fNiXCRss29RDtiHqU2Ih6KM4q6qtKxqWKfvg22dG+XMZYShTt2KnCT9nETx\/6LqvOH760DJvxyzb1EO2IepTYiHqdltvSOnaobuxXvlcj+lG+Vr\/6ldaxEY1RYiPqIeqbRF\/6UCJshJ0KX6iJnz7RPy3r\/OFLy7AZu2xTD9GOqEeJjaivEq+P5T7U8ccYbHwofJT4KVXeBExg8j6f0VbHCzhV+gLHrmtb9tctflWfNB42\/RiPHWXYtGGnwke\/OtEWfWlP6+HHV9eGb5MYG3GixMc46lGGTT1EP\/yp8K1qT9uiz7qS\/mlsbHzrxkQb\/eqUthMP4aMvdip8dW2r\/IyNNsY1EWPoR4mwUxEPfyp80Qd7VVv0WVe2Gd+kb9on7Jg\/6rFe6rRR1ok2RFuMWa6Hnz51bav8jIs2xjURY+hHibBTEQ9\/KnzRB3tVW\/RpW0Y8YqO24+0\/HgETmPHYZzlz+gLGDqWL5QWf1vuyYy7KTTHpk2pd\/7r1pmOx143fpq1uzjHjfDl3bcH+WS9l2gFfnaIPbWFHSYxU4acv\/rQe9tgla+uyBsY33Rt9N81FH+Ih7LT\/cj3a8NcpbQ87SuKnCj9x8Kf1sMcuWdtQayA2Svc+1FzG7YeACUw\/HCcXhRcxL+bQ0BtsO1+sKy3brDEdF3ab8fatJxAs0zJ64uOcUfhKKmP9rJk9UMdG2PgQ9S4iBvFQlzibxhJ\/WTEGP+tA4SuxjH2wdvZCHTuEL+wo6VPnj3bLfAiYwORzFjtbyaoXKC9a2gZbyICBWXuX8G3Hb+q\/qb3LWmNs1zk4a2JQEpMyrePrKuIRI0rmQFGnbRt1Hb\/NnKvGxFrYF4r6qv5N\/MQINenfRx\/mI06U7AVFnbZt1HX8NnM6Zh4EZp\/A8OJC8zjuP+0y3pjYewhf9MAOP2X415VNxqzqs8rPfGnbcp21IfrQ1kT0ZUwqfIylTP340LKfOn6EnY7BxkcbwsaHqKdK22hH+NI+q+wm\/ehDzFT4VsXs4iduOg82PmJSUg9Rr\/PTHm20h\/DRFqIebZTUo416qrQt+uBL+zS1GUcMyhiDjS9EPdq2LYkRIu62cVaNIzZxU+GjP2UTP33oy5hU+GgLUV\/Vnvqx6RvjosRH27ZiPLEol2Pgo21Z+Jf7Ws+PwJwSmK\/R59JyURH21zpM3MG+Uy1vN23Dpj1K7FDqw07Vtk\/dWGKEHxtFPUp8daJ9lZ+2UNonfFFGW9Qp8UUZNvUQvlTLfurRjp0q9YcdJf3CXlem\/bBTpePwr6unbam9PC7a8KcKP2UTP33oG0rr2CHasSlD1FFaT23aQqk\/7CjpE3ZdWdeOL1Q3Bh\/tlKlSX9iUvB+FqDMmSuxQnS\/aolzVB3+q6E\/ZxE8f+obSOnaIdmzKEHWU1lObtlDqDztK+oSdlsv+dXXalpXG0s6XwKwTmHyPxZVJQAJzJpA+UOfMwb3nQiDPdcw6geFNIs9jcVUSkIAEJCABCawjMOsEZh0Y2yQgAQlIIA8CrkICdQRMYF6p8F3zuk9jnp6eKiUD74B3wDvgHSjxDrw+5ib5a\/YJTJPk5eOPP64uLy+VDLwDs7wDvvZ9\/yv7DvzoRz9a\/E\/41LKYWScwm5IXDpts+ze\/+U11d3dXPTw8ZKubmxuWm\/06c2a4am2yfaiCwWff+Wn1x+\/+vLM+\/9b3F\/f1Bz\/4waLM\/fW16m7k7o9zmzPfYDDXu8v+eYYtXmgT+23WCQxnSRITor5K5+fn1cXFRbZifaydMud1lrg2mI7JNgdmweDl6JtVX4Ipe6MkPrbq9z0GrnPnGwz6urfEgSl3lZL42LmK9bHOKWrWCQx\/7iXVFA\/YPUlAAhKQgASmSGDWCcyUDvQb3\/hG9dFHH1WU\/e7LaDCV7TD34OTkxHs7DNpFVO\/uAsMgv3l3B8HaKqgJTCtc+XbmjeonP\/lJvgsseGWyHe7wZDscWyLLFwrDSLbDcG0TNfsEps1m7CsBCUhAAhKQwDwImMDM45zdpQQkIAEJzIvA5HdrAjP5I3aDEpCABCQggekRMIGZ3pm6IwlIQALjE3AFEhiYgAnMwIANLwEJ5EuAH1Q5ZT0\/P1doynvctLe4fR989h\/VB5\/9e2dFPLiiTfMP1R7rmHNpAjPn03fvEpgugY0748Ey9X8m5Hvf+1714x\/\/uKKc6z8HcHV1tbgLf\/kv\/1j99T\/\/Q2cRh4D8aIUx2U71nweAbVOZwDQlZT8JSGBSBEhg+BHrc\/4x+7n\/Uwh9rI9L20ecsWLUrX\/K\/zwA+20qE5impOwngTYE7FsMAX7UOj8G\/sMPP6xyFmtMxScLaT1nu8la0z6p3WVfxOGnrW8Tg7Gh5fHhjzJtDx9l6g8bf6rwrypZP\/3Tdu5sMS+wARdqAjMgXENLQAJlEODTmNy\/Tvru\/\/xfk\/wXhetuCA\/tOn8bH\/\/G3XIcfE1i0I+xIerL46KNMtroRz1EPdrSMtopV\/VZ7t+kXzpmDrYJzDRP2V1JQAItCJDA8HXSZ9\/5afXH7\/48O33+re9X\/+8Pv2+8Ix52oRhEHZsShU2Zqq4NH0r7YeMLUUdRp6SeKvXV2eGLkrHYIeoo6pTUxxBzo65zLycxxERd485hvAnMHE7ZPUpAAo0I8C8N56pGG3jtxMOPh2KI+qu71S\/GMJ5BYVPHxoew8YXqfPTBv0nEoE+U2Ijx+ELU8aM6H\/46MQ7RRolSm3oIfxO1mb9JPPqwhiHiEnuKGiaBmSIp9yQBCUhgJgR4iKZb5cGKUh998KHUn6PNWhFro0SpTT2Ef5Pou6nPNu3EhSfaZvzcxpjAzO3E3a8EJDBLAvFwpEQ8JCmbwKBfKO0fPmKl\/qnbfe6XWHCEGTY2oq7WEzCBWc\/HVglIQALZEuCBl4qF8vBLfdTxbyvGp\/EiTuqjD37KOj9tKG2nnira6nwRkz5p+zqbvoxL++BL66ts+jE2RD364qNOibCjDRtfiHq0pWW0U6Z9sPGh5f60pT7tqjKB8RZIQAISKJAAD7RlxTZSf\/go8VOi1Kb+XlVV58cXSvst+2gLHyV1tGxTR7SlCl+UtGGHqCPqlCi1qaeibTkZSNvX2YwNpf3wUadE2KnwhVJ\/2NEWZfijDD8lPtYfNnX1JwKzSGC4AH\/a8p9btKE\/91qTgATmSOCDnn7c\/Ac9\/Mj6NMYcz6KvPZf+8C99\/X2dY12cyScw65IT2rgcCLsOkD4JSGB3BMaaiR9gxw8H48fE9\/Hj5vuOwbpYH+sci5HzSiA3ApNPYEhOcoPueiQggbwIkBjk\/k8KsL68qLkaCYxLYPIJzLh4nb0sAq527gRIZHLW3M9n2\/3v+hP2Xc+3LZfSx806geHTGS4awi79MF2\/BCSwHQF+Em\/u\/5TA8r8+zPvW8m7DF+VyO\/V1bbQPpSbzpn1Su8uaiMP7O2WqLjE3jY35NvWzvRuBWScwXGYuGsJeh5I3uNDLy0s1hIwp11zvwLrXRpe2MfebrpvXNv+UwMdn\/1b909++y04fnf5nxfqqhv\/xntawa7bd+tgD7+tpHOzQ0BtnHuYfcp5Vrx\/uc2jI+ceOPesEpg18\/jXQy8vLCt3e3laPj49Zicv6\/Pyc1ZpyY7TtemT7WHG32rxemvYlLtr2bLqMY97ldX77rz6vctXyWtfV48FJmSrGhC\/qyyXt+KIMO63jQ\/hC1FHUKamnSn11dviiZCx2iDqKOiX1JqIvWtWXtlD0iTplnQ9\/KNp3Vb579672Pf\/+\/n7xrOJ5xbNrV+vZ9TxJArPrqcuajz9A9\/DwUKHr6+vq9PQ0K52cnFTHx8dZrSk3RtuuR7an1eHh4SAv2KOjo9Hu7VB7GgTUiqDx4IxyRbeFm08EFsbrb9iIca\/V2l+00YfGsKlj40PY+EJ1Pvrg3yRi0CdKbMR4fCHq+FGdD\/8qNelf12edj7nq2vEPrVXv+TyjeFahm5uboZcxWvxZJjDxAuDSYSPsdafAX2G8uLio0NnZWbW\/v5+VDg4Oqr29vazWlBujbdcj2\/d3fd3rY9s2zmTMe7vtunMZx\/tWqrp1RXtd2zof49J23idR6qMPPpT6c7RZ62DrGikwr5868YziWYV4do20vMGnnUUCs3xx0zo2Gpy0E0hAAhIYgQDJBeo6Ne+ToTRW+PqYI43bt537+vre7xzizSKBmcNBukcJSGC2BNZuvI8EgxgkAKGYMOqU9MFPST1EHX+IerSFL8poizpl+GIMdfxNRF\/G0Tds6tj46kQ7SvtQR6mvbmzqa9s\/HavdjIAJTDNO9pKABGZA4NMv\/qJ6\/q\/8VIe+7mEavrTkQYpSX8QLX9SjrPPjC6X9ln20hY+SOlq2qSPaUoUvStqwQ9QRdUqU2tRT0cb+8WEj7FWiHaXt1FH4NtnMl\/aJcZb9EjCB6Zen0SQwPwIT2DE\/vI4\/K\/D3fzit\/u5f\/yY7sa7\/8eYbFetsi5sHKWo7bkr9d73\/Xc83pbNqsxcTmDa07CsBCUySAIlB+jcN+dsbuel\/\/5\/\/O0n2OW2qLvGo8+W05jmvxQRmzqc\/jb27Cwl0IsDP+UEEIZHJVayPdaqnau4MuAuqqkxgvAUSkMAsCZCo8LURP+iLH\/il3v+gTjnkz4E7y93lDs\/yxfvlpk1gvgSxdeFACUigSAK8+ef+tVHXr7F+9atfVb\/85S+rTz75ZPFDOLvGK3F8\/CC3z77z0+qP3\/15Z33+re8v7vsvfvGLUdlydxcLmfFvJjAzPny3bAOpogAAEABJREFULoG5EyCJ4Yd9TVnf\/va3Fz+Ac8p7XLc3Pqngnr8cfbPqS8RjzjHZcndZR8nqunYTmK4EHS8BCUhAAhKQwM4JmMDsHLkTSkACEpDA+ARcQekETGBKP0HXLwEJSEACEpghAROYGR66W5aABMYn4AokIIFuBExguvFztAQkIAEJSEACIxAwgRkBulNKYHwCrkACEpBA2QRMYMo+P1cvAQlIQAISmCUBE5hZHvv4m3YFEpCABCQggS4ETGC60HOsBCQgAQlIQAKjEJhpAjMKayeVgAQkIAEJSKAnArNIYN68ebMSF21oZQcbJCABCUhAAhJ4TyCj3yefwKxLTmh7+\/ZthbAzOheXIgEJSEACEpDAGgJFJTBpkpHaa\/a3SE7WtUcbSUzYlhKQgAQkkCUBFyWBrwgUk8CQsESSETblVzvZ0iAG2nK4wyQgAQlIQAISGIFAMQnMUGxIipBJzFCEjSuBCRFwKxKQQDYEiktgSDRIOHZN8OnpqQq9vLxUSgZzugNDvd7mxNC9jvOeMce7G88qyqH2n0PcYhIYkpY0eUntXYC8urqqLi8vF7q9va0eHx+zEhf1+fk5qzXlxmjb9WTEdrTz5W4N8TojLtr2bBy3\/n3Iu\/tYcb\/mdnfv7+8XzyqeWTy7hth\/DjGLSWCARRJDiVKb+tC6u7urHh4eFrq+vq5OT0+z0snJSXV8fJzVmnJjtO16ZHtaHR4eDvISOzo68t4O+F7i3Z3n3eUZFc+rm5ubQV67OQQtKoHhUxcEuCix2yrGkgRhI+x1cc7Pz6uLi4uFzs7Oqv39\/ax0cHBQ7e3tDbumzPa8qzOQ7fu7vu71sW0bZ+i9fc8XFn3Lu\/ue7bb3c904zirXu8szKp5XPLvW7aPktmISmOUkg4QDXxP49E37pXVslLZrS0ACEpCABCSQN4FiEpiqqvIm6eokIAEJSEACEtgZAROYnaF2IglIQAISkMAYBKY5pwnMNM\/VXUlAAhKQgAQmTaCYBIY\/pxJ\/5oUS4Zv06bg5CUhAAhMg4BYkMASBYhIYNk\/CkgqfkoAEJCABCUhgfgSKSWD4xGX5eOp8y32sS0ACcyfg\/iUggSkSKCaBmSJ89yQBCUhAAhKQwHYEsk9g+JQFsT3KVHydhF9JIGcCrk0CEpCABPonkH0CQ5KC2DplKnxKAhKQgAQkIIH5Ecg+gYkjIXEJ27INAftKQAISkIAEpkegmAQG9OnXR2HjVxKQgAQkIAEJzIvA4AlMXzhJWOJTGErUV2zjSEACEpCABCRQFoFiEpiysLpaCUhAAhKQQCcCDt5AwARmAyCbJSABCUhAAhLIj0BxCQxfHfF1EsLOD6krkoAEJDABAm5BApkTKCaBSZMVbJQ5W5cnAQlIQAISkMBABLJOYPiUZZMG4mJYCUhgXALOLgEJSGAtgawTGD5lCbGLsKPE10QkQev6bWpfN9Y2CUhAAhKQgAR2TyDrBKYPHJuSk03tfazBGAUScMkSkIAEJJA1gcknMHxak\/UJuDgJSEACEpCABFoTKCaBIRHh05JU+FrvuIwBrlICEpCABCQggTUEiklg2AMJSyp8XUQyRLwuMRwrAQlIQAISkMDuCdQnMLtfR+2MJBiIRso60bYLPT09VaGXl5dKyWBOd2Co19icGLrXcd4z5nh341lFOdT+c4ibdQLDpyMIUJR1oq2LSIoYHyV2na6urqrLy8uFbm9vq8fHx6zERX1+fs5qTbkx2nY9sn2suFt1r4uuPuKibc\/Gcevfh7y7u7+7OdzJ+\/v7xbOKZxbPrq6v01zHZ53ADA0tEiLmwaZcpbu7u+rh4WGh6+vr6vT0NCudnJxUx8fHWa0pN0bbrke2p9Xh4eGql0Yn\/9HRkfd2wPcS7+487y7PqHhe3dzcdHqN5jw46wSGT0U2aRu4xGw77vz8vLq4uFjo7Oys2t\/fz0oHBwfV3t5eVmvKjdG265Ht+7ve9jXTpD9n4r19zxcW3fXnsby773k0uYtt+3BWud5dnlHxvOLZ1XZvpfTPOoHhU5EQQMOOEl8T0T\/tt6me9tWWgAQkIAEJSCA\/AlknMPnhckUSkMA6ArZJQAIS2BUBE5hdkXYeCUhAAhKQgAR6I1BMAsPXPvzZlVT4eiNhoAkQcAsSkIAEJDAXAsUkMBwICUsqfEoCEpCABCQggfkRKCqBST99CTunI3MtEpCABCQgAQnshkAxCQwJS\/rpS9i7weQsEpCABCQgAQkMRGCrsMUkMFvtzkESkIAEJCABCUySgAnMJI\/VTUlAAhKQQGMCdiySQDEJDF8Z8TVSkZRdtAQkIAEJSEACvRIoJoGJ5IUyVa80DCYBCUhg9wScUQIS2IJAMQkMn8DUaYs9O0QCEpCABCQggcIJFJPAwDn95CVs\/EoCEuhAwKESkIAECiRQTAJDwsInMDCmRNhKAhKQgAQkIIH5ESgmgZnf0cxmx25UAhKQgAQk0JqACUxrZA6QgAQkIAEJSGBsAsUlMHx1xNdJCLszQANIQAISkIAEJFAcgWISmDRZwUbF0XbBEpCABCQggYkQGHsbxSQwgOJTF0qU2tSVBCQgAQlIQALzIVBMAkPCkn7qgo2vyVGt60cbahLHPhKQgAQkkAsB1zF3AsUkMNse1LrkhDYSIYS97RyOk4AEJCABCUhgtwQmn8CQnOwWqbNJQAJzIOAeJSCBcQlMPoFZh9fkZh0d2yQgAQlIQAL5EigmgSHZ4GueVPjyRevKJDAkAWNLQAISmDeBYhIYjomEJRW+PkRSRNx1sZ6enqrQy8tLpWQwpzuw7rXRpW1ODN3rOO8ZXe7nurE5n2c8qyjX7aH0tqISmCFgN0lemPfq6qq6vLxc6Pb2tnp8fMxKXNTn5+edrSm3\/Q+5Htk+VtwtXgd9i7hoyPObc2zv7jzv7v39\/eJZxTOLZ1ffr9tc4s06gWmavHBYd3d31cPDw0LX19fV6elpVjo5OamOj4+zWlNujLZdj2xPq8PDQ14Gvevo6Mh7O+B7iXd3nneXZ1Q8r25ubnp\/3eYSsNAEphs+EpeIgB0KX115fn5eXVxcLHR2dlbt7+9npYODg2pvby+rNeXGaNv1yPb9Xa97XXT1cSbe2\/d8YdG3vLvv2Xa9p3XjOatc7y7PqHhe8eyqW\/8UfLNIYJb\/fEvUKVNN4UDdgwQkIAEJSGAlgQk1FJXApJ+UYE\/oHNyKBCQgAQlIQAItCBSTwJCw8GlJ7A0bX9QtJSABCUggewIuUAK9ESgmgeltxwaSgAQkIAEJSKB4AiYwxR+hG5CABBoTsKMEJDAZAiYwkzlKNyIBCUhAAhKYD4FiEpj0z7zwZ18QvvkclTudAAG3IAEJSEACPREoJoFhvyQsqfApCUhAAhKQgATmR6CoBIZPXeKIUjt8lhsI2CwBCUhAAhKYCIFiEhgSFj59gXvYlNSVBCQgAQlIQALzIrDLBGZeZN2tBCQgAQlIQAKDESgugeFTl\/gkZjAqBpaABCQgAQlkQ8CF1BEoJoEhaUmTl9Su25g+CUhAAhKQgASmS6CYBIYjIImhRKlNXUlAAhKQwDAEjCqBHAkUlcDwqcuycoTqmiQgAQlIQAISGJZAMQkMiUt86kKJhkVjdAlIIA8CrkICEpDA1wkUk8B8fel6JCABCUhAAhKYKwETmLmevPtuTMCOEpCABCSQH4HiEhi+OuLrJITdB1Ji9RHHGBKQgAQkIAEJ7IZAMQlMmqxgoz4Q5Z+89LFLY0hAAhKQgASmRaCYBAbsJBup8HVVX4lQ13U4XgISkIAEJCCB5gQ2JjDNQw3bk8SFZCMVvmFnNboEJCABCUhAAjkSKCaByRGea5KABCQgAQmsIKB7YAImMA0BPz09VaGXl5dqW0WMvsq6dfQVO+LUzZGrL9bcV1m3z75iR5y6OXLzNXyZtO62vM9g0le5HD\/Xel\/7jTh1+4y2vsq6OXL0tb6UDQcs77UvrhFnOX6besSgbLidIrtlncDwFVEIumFHiW9Xurq6qi4vLxe6vb2tHh8fW+u3v\/1t9bOf\/WwRI2J1LX\/4wx9WxOWiPj8\/V7\/73e8Gm2ObPe9yDByG4AtT2LKXoeYgLvFzFfsf4rVGXMS+YTDE+RGX+LmK9Q2y79f3G98XHivu19zu7v39\/VfPGZ5dQ+w\/h5hZJzDpn3dZZe8K4t3dXfXw8LDQ9fV1dXp62lpffPFF9fvf\/7767Ds\/rf743Z931uff+v4i3vHxcXVyclJRfv755wvfx2f\/Vv3T377rrI9O\/3MRj9jb7HmXY4bie3R0tGDLXmKOufE9PDyshvhPtqdV3CnfF9q\/p\/Ka3KQ53l2eUfG8urm5GeKlm0XMrBOYZULxyUtaLvcZqn5+fl5dXFwsdHZ2Vu3v728l1vdy9M2qLxGPtRwcHFR7e3uLNeH79l99XvUl4jFHCWKtfbElDvHYd7DFxtcXW+IQj7i5i3W2UKOu7Fm2+wtW3Le+REDY+r7w\/n0aHn0LvrneXZ5R8bzi2dX33nOJV0wCQ9LCpzCAo0TYfajPWH2sxxgSkIAEJCABCawnUEwCs34btkpgiYBVCUhAAhKYNAETmEkfr5uTgAQkIAEJTJNAcQkMX\/fwdRLCzvRYXJYEJCABCUhAAgMSKCaBSZMVbDQgF0NLQAISkIAEJLBzAs0nLCaB4ROX5W3V+Zb7WJeABCQgAQlIYHoEiklgpofeHUlAAhKQQG4EXE85BLJPYPiUBYGUMpVfI0FFSUACEpCABOZHIPsEhiQFcTSUqfApCUhAAtMh4E4kIIGmBLJPYGIjJC5hW0pAAhKQgAQkMG8CxSQwHFP69VHY+JUEJNAPAaNIQAISKIVAMQkMCUt8CkOJSoHsOiUgAQlIQAIS6JdAMQlMv9s2Wp4EXJUEJCABCUigGQETmGac7CUBCUhAAhKQQEYEiktg+OqIr5MQdp8sjSUBCUhAAhKQQBkEiklg0mQFG5WB2FVKQAISkIAEJk1glM1lncDwKcsmjULNSSUgAQlIQAISGJVA1gkMn7KEoBR2lPiUBCQgAQnMnIDbnyWBrBOYWZ6Im5aABCQgAQlIYCOByScw8RXUKhKb2leN0y8BCUjgSwIWEpDACASKSWD42iiSjSjxrWNGP\/og7OW++GhD2Mvt1iUgAQlIQAISyJNAMQkM+Eg0UuFTEpg9AQFIQAISmCGBohKYGZ6PW5aABCQgAQlIoIbArBMYPs3hqyOEXcNH12YC9pCABCQgAQnsnMCsE5hIXEhesNfRf3p6qkIvLy\/VNloXv0tbupYucdaNTefI1V63\/i5t6X67xFk3Np0jR3vd2ru0pXvtEmfd2HSOHO11a+\/Slu61S5x1Y9M5crXXrb9LW7rfLnHWjU3naGPHs4pyXfzS28pPYHZ0AldXV9Xl5eVCt7e31ePjY2s9Pz8Pstp3794tkivioyEmYY5t9rzLMUPtnbiIvVDOke9Q+yYukm3\/t4rXLA8w+KL+Z6gq5uDscmCvzX4AABAASURBVNZQeycuYu+UOfG9v79fPKt4ZvHsGmJtOcTMOoFJPxVJ7THA3d3dVQ8PDwtdX19Xp6enrXV4eDjI0o+Pj6uTk5OKcsg5ttnzLscMtfejo6MFW\/Yy1BycHfFz1VD7lu1pNRRb7pTvC8Pxzfnu8oyK59XNzc3K507pDVknMPHVTiQvlMtadwDpeOzoSwxsfNgIG98qnZ+fVxcXFwudnZ1V+\/v7W2lV\/C5+1nJwcFDt7e0t1tQl1qqxzFGCVq2\/i599B1vsLrFWjSVu7lq19i5+9izb\/S4IV46Fre8L79+nV0Lq0ADfXO8uz6h4XvHs6rDNrIdmncBAjsQCpTb1EP51quuHL8Zgo6hbSkACEpDALgg4hwS6Ecg+gYntmWQECUsJSEACEpCABIpJYDgqvupJhU9JQAIS2IaAYyQggbIJFJPAkLjwKUwqfGXjd\/USkIAEJCABCWxDoJgEZpvNOUYC+RJwZRKQgAQk0IWACUwXeo6VgAQkIAEJSGAUAiYwo2Aff1JXIAEJSEACEiiZQDEJDH\/2hT\/zkgpfyfBduwQkIAEJSEAC2xEYKYHZbrEkLKm2i+IoCUhAAhKQgARKJ1BUAlM6bNcvAQlIQAIS6ETAwV8RMIH5CoWGBCQgAQlIQAKlEDCBKeWkXKcEJCCB8Qm4AglkQ8AEJpujcCESkIAEJCABCTQlUEwCw98+arop+0lAAhMl4LYkIAEJfEmgmATmy\/VaSEACEpCABCQggaqYBIa\/Pu2nMN7YkQk4vQQkIAEJZEKgmAQmkhfKVJlwdBkSkIAEJCABCeyQQDEJDJ\/A1GmHrMafyhVIQAISkIAEJLAgUEwCw2rjk5ewKTcpHVPXd1N73Rh9EpCABCQgAQmMS6BNAjPqSkk0+AQmFoGNL+p1Je30Q9jLffDRhrCX261LQAISkIAEJJAngWISmKHxkcQMPYfxJSABCUhgjgTc8xAEZp\/A8MkLGgKuMSUgAQlIQAISGIbA7BMYPnlBJjHDXDCjSkAC4xNwBRKYIoFiEpg0ySDZQPh2dShPT09V6OXlpdpGQ601Xcsu5kjny8nexd53MUdOTGMtu9j3LuaI\/eRU7mLfu5gjJ6bpWnax913Mke5pkx3PKsqh1pZD3GISGGCRsKTCtytdXV1Vl5eXC93e3laPj4+t9fz8PMhy3717t0iuiI+GmIQ5ttnzLscMtXfiIvZCOUe+3fa9mhhxkWxXM9q2hdcsDzD4om3jrBvHHJxdzhpq78RF7J1yHadt27ble39\/v3hW8czi2bXt\/LmPKyqB4VOXVLuEe3d3Vz08PCx0fX1dnZ6ettbh4eEgSz4+Pq5OTk4qyiHn2GbPuxwz1N6Pjo4WbNnLUHNwdsTPVUPtW7an1VBsuVO+LwzHN+e7yzMqnlc3NzeDPHdyCFpMAkPikn76go1vHcToQz\/s6EsdGx82wsa3Sufn59XFxcVCZ2dn1f7+\/lZaFb+Ln7UcHBxUe3t7izV1ibVqLHOUoLr1d\/Wx72CL3TVe3Xji5q66dXf1sWfZ7nfFWDsetr4vvH+frgXU0QnfXO8uz6h4XvHs6rjVbIcXk8BsS5DEBKXj0zo2Stu1JSABCUhAAhLIm8DkE5jx8bsCCUhAAhKQgAT6JpB1AsNXOyE2HnaU+JQEJCABCUhAAhMksGFLWScwfLWzSRv2Z7MEJCABCUhAAhMkkHUCs8w7PnlJy+U+1iUgAQlIQAI9EDBE5gSKSWBIWuo+jcmcr8uTgAQkIAEJSGAAAsUkMAPs3ZASkIAE8iXgyiQggbUEiklg+PSFT2HW7sZGCUhAAhKQgARmQaCYBCZOgyQmVfgtJSCBXgkYTAISkEDWBIpJYEha+BRmWVnTdXESkIAEJCABCQxCoJgEZpDdGzRfAq5MAhKQgAQksIZAMQkMn7zwKcyavdgkAQlIQAISkMBMCBSTwETyQplqoHMyrAQkIAEJSEACGRMoJoHhE5g6ZczWpUlAAhKQgARmRmB32y0mgUk\/dUnt3aFyJglIQAISkIAEciFQTAKz\/OkLAPFRKglIQAISkAAE1HwIFJPALB8JyQufxCz7rUtAAhKQgAQkMH0CxSYw0z8adygBCZRHwBVLQAK7ImACsyvSziMBCUhAAhKQQG8Eiklg+LpoWXyNtIlEjFnXjz7r2m2TQCkEXKcEJCCBuRAoJoEhWVnWpkMiMYkx2HX9V\/nr+uqTgAQkIAEJSCAPAlknMCQXm5QHRlfxnoC\/S0ACEpCABHZDIOsEJj49qSvBg59SSUACEpCABCQwLwJZJzCrjoJPZeqSl1X9V\/n7irMqvn4JSEACEpCABIYhUFQCQ8KB+khe2uJ8enqqQi8vL9U2ajtn0\/7pWpqOadsvnSNXu+2emvZP99t0TNt+6Rw52m3307R\/utemY9r2S+fI0W67n6b90702HdO2XzpHrnbbPTXtn+636Zi2\/dI52tjxrKJsOGeR3YpIYEhaEIkL6pM0cYkXJXadrq6uqsvLy4Vub2+rx8fH1np+fq4L3dn37t27RXJFfNQ5YE0A5thmz7scM9TeiYvYC2UNns6u3PkOtW\/iItl2vkJfC8Cd4gEGX\/S1Dj04mIOzy1lD7Z24iL1T9oDzayG25Xt\/f794VvHM4tn1tcATcWSfwJBYkLSgvpkTExE3Suw63d3dVQ8PDwtdX19Xp6enrXV4eFgXurPv+Pi4Ojk5qSiHnGObPe9yzFB7Pzo6WrBlL0PNwdkRP1cNtW\/ZnlZDseVOFfO+sMX7adPXylB8c767PKPieXVzc9P5GZNrgKwTGJIXwFGuEu2rRFIS47CjH76wm5bn5+fVxcXFQmdnZ9X+\/v5Wajpfm36s5eDgoNrb21usqc3Ypn2ZowQ13U+bfuw72GK3Gdu0L3FzV9O9tOnHnmW73wZZ476w9X3h\/ft0Y2gtOsI317vLMyqeVzy7WmyrqK5ZJzAkHZu0iXaMT\/vhW1dP27QlIIHJE3CDEpBAgQSyTmAK5OmSJSABCUhAAhLYAQETmB1AdgoJrCVgowQkIAEJtCZgAtMamQMkIAEJSEACEhibgAnM2Ccw\/vyuQAISkIAEJFAcAROY4o7MBUtAAhKQgAQkMH4C4xlIQAISkIAEJCCBlgRMYFoCs7sEJCABCUggBwJzX4MJzNxvgPuXgAQkIAEJFEjABKbAQ3PJEpCABMYn4AokMC4BE5hx+Tu7BCQgAQlIQAJbEDCB2QKaQyQggfEJuAIJSGDeBExg5n3+7l4CEpCABCRQJAETmCKPzUWPT8AVSEACEpDAmARMYMak79wSkIAEJCABCWxFwARmK2zjD3IFEpCABCQggTkTMIGZ8+m7dwlIQAISkEChBLZMYArdrcuWgAQkIAEJSGASBCafwLx586ZCq06LNrSqXb8EJCABCUigNwIG6o3ApBMYEpO3b99WCHuZGj7aEPZyu3UJSEACEpCABPIkMOkEJk\/krkoCEpDAaAScWAKTITDrBIZPXiZzkm5EAhKQgAQkMCMCs05gZnTOblUCeRBwFRKQgAR6ImAC8wqSP\/+y6dOYp6enKvTy8lJto9epBvmVrmWQCV6DpnPkar8uc5Bf6X4HmeA1aDpHjvbrEgf5le51kAleg6Zz5Gi\/LnGQX+leB5ngNWg6R6726zIH+ZXud5AJXoOmc7Sx41lF+Rpmsr9mn8A0SV44\/aurq+ry8nKh29vb6vHxsbWen58J1bvevXu3SK6Ij3qf4DUgc2yz512OabD31520\/0VcxF4o20fYPCJ3vkPtm7hItpvvSNse3CkeYPBFbcc36c8cnF3OGmrvxEXsnbIJr7Z9tuV7f3+\/eFbxzOLZ1XbeUvrPOoFpmrxwmHd3d9XDw8NC19fX1enpaWsdHh4SqncdHx9XJycnFeWQc2yz512OGWrvR0dHC7bsZag5ODvi56qh9i3b02oottwp3xeG45vz3eUZFc+rm5ub3p85uQScdALD10IkKQg7oFNPbeoofHXl+fl5dXFxsdDZ2Vm1v7\/fXq9j6mJ39bGWg4ODam9vb7GmrvHqxjNHCapbe1cf+w622F3j1Y0nbu6qW3dXH3uW7X5XjLXjYev7wvv36VpAHZ3wzfXu8oyK5xXPro5bzXb4pBMYqJO4IOxQ1ClTRbulBCQgAQlIQAL5EKhbyeQTmLpN65OABCQgAQlIoGwCJjBln5+rl4AEJCCBwQk4QY4ETGByPBXXJAEJSEACEpDAWgImMGvx2CgBCUhgfAKuQAIS+DoBE5ivM9EjAQlIQAISkEDmBExgMj8glyeB8Qm4AglIQAL5ETCBye9MXJEEJCABCUhAAhsImMBsAGTz+ARcgQQkIAEJSGCZgAnMMhHrEpCABCQgAQlkT8AEZuMR2UECEpCABCQggdwImMDkdiKuRwISkIAEJDAFAgPvwQRmYMCGl4AEJCABCUigfwImMP0zNaIEJCABCYxPwBVMnIAJzMQP2O1JQAISkIAEpkjABGaKp+qeJCCB8Qm4AglIYFACJjCD4jW4BCQgAQlIQAJDEDCBGYKqMSUwPgFXIAEJSGDSBExgJn28bk4CEpCABCQwTQKzT2DevHlToWke74i7cmoJSEACEpDAgARmncCQuLx9+7ZC2ANyHjz08\/Nz9etf\/7r69NNPB59rbhMEW8q57X3o\/cKUe0s59FxzjA9X+Pq+0P\/pB1vK\/qMbsQmBqSYwTfY+qT68iD755JNJ7SmXzfDmL9thTkO2w3CNqL4vBIn+S+9u\/0zbRjSBaUvM\/hKQgAQkIIHJEihnYyYwDc\/q6emp6qqY6oPP\/qP64LN\/76yIx7rCjvLTL\/6iev6v7op4zJG7Yq0f9Mw34rL\/sOfGN\/Yt2+7vA9yjVEOxZY6IHeXc7m3KYK53N85+iqUJzIZT\/fDDD6vz8\/Pq6uqqury87CRiMN1f\/ss\/Vn\/9z\/\/QWcQhHnER9scff0xR\/f0fTqu\/+9e\/6SziEJD4Xfc\/9HjWyFrh0iffYEp8xBxwmRPf2Ldsu70H1L0GhmJLXMR9jTtcwr2tY9TFFwzmenfZP88wnmXchSnJBGbDaXLod3d31cPDg5KBd8A74B3wDhR3B3iGbXjUFdlsAtPg2EhiLi4uKiUD78DU74D7845P7w7wDGvwqCuuy6wTmPjr0\/wVauziTs8FS0ACEpCABGZKYNYJDGdO4oKwlQTGJuD8EpCABCTQjMDsE5hmmOwlAQlIQAISkEBOBExgcjqNjmvhq7BuIRy9igBs0ap2\/dsTgCvaPoIj1xGQ7To627fBNdX2kRy5LQETmG3JZTaOF1JmS5rMcmDL14wIezIby2Aj8IQrws5gSZNagkyHPU7ubWjYmYxeRyCrBKZugfqaEeBF1KynvSQgAQlIQALlEzCBKf8M3cHABEwOhwMs2+HYGnl4AnzChYafaeMMs+xgAjPLY3fTEsiHAA8AZDLT75nItF+eddG4swjWde36hiVgAjMsX6NPiABvUrxZTWhLWWwFpggH\/ul8AAADgUlEQVS+WSzIRbQnMMMR3NkZbjurLZvAZHUcLiZXAjxcfcPq\/3Tg2n9UIwaB4Btl+C27E5Bpd4ZdI5jAdCXo+MkT4I3K5CXrY3ZxNQS4s4imKLGVBKZCwARmKifpPgYlQBITGnSimQXnwRpcsWe2fbdbMAHuq3d33AM0gRmXf6+z84LqNaDBFgTgmmrhTH\/T7kQg2HYK4uCVBOC7stGGTgRgizoFcfDWBExgtkbnQAlIQAISkIAExiJgAjMW+f7mNZIEJCABCUhgdgRMYGZ35G5YAhKQgAQkUD6B7glM+QzcgQQkIAEJSEAChREwgSnswFyuBNYR4G9F1LWv8qd9m\/RJ+0\/dlsfUT3j8\/bmCbgRMYLrxc7QEJCABCUhAAiMQMIEZAbpTSkACEhifgCuQQNkETGDKPj9XL4FWBOJrEcrQqgC005aW2Ah\/iHqq1L\/OZgztlCHqqxR9KKMPdqrUjx1t2GhVfdlP31TRHmXapi0BCYxDwARmHO7OKoHRCPAQ5odvhagvLwYf7eGPOj5EnTZK6qnw0bZJtNO3ydhV\/dKx2PQjLsLGh7ARNsKmD6IeSv20IXzRHiU+2pQEJDAeAROY8dg7swRGIcBDeN3EPJyX+yzX141fbot4lMttTePSLx1PPWLhD4WPMu1TV8fXVBE\/yqbj7CcBCQxHwARmOLZGzpqAi6sjwAOaBz9lXfuYvlhXujZs\/KGh1hfx03KouYwrAQk0I2AC04yTvSRQBAEesDzU08VSx5\/6VtlN+60an\/qJlc69XE\/7brKJQx9ioKjjG0Njzz\/Gnp1TArkRMIEZ6UScVgJDEYgHPA9ZRL3tXIxh7KZx0Y++IXybxrVtJ2bEp6RODErqIXxtFWMpibc8Hh9tqfAt97MuAQnsloAJzG55O5sEdkKAB2wonRBfWscOX5T4UNSjxBdKfdipog8lfspQWk\/tuvbwRUn\/UPgowxdl+ChDtIVNmdaxQ7SF8KU29VD4LSUggZ0T+GpCE5ivUGhIQAISkIAEJFAKAROYUk7KdUpAAr0T4BOV3oMacNoE3F02BExgsjkKFyIBCUhAAhKQQFMCJjBNSdlPAhKQwPgEXIEEJPAlAROYL0FYSEACEpCABCRQDgETmHLOypVKYHwCrkACEpBAJgRMYDI5CJchAQlIQAISkEBzAiYwzVnZc3wCrkACEpCABCSwIPDfAAAA\/\/9KTDSYAAAABklEQVQDABTpj6Cl52flAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:582af15e]
%   data: {"dataType":"text","outputData":{"text":"[15:29:29][INFO]  --- A08 | Section 5: Isotope pattern scoring  [Analytics L3] ---\n","truncated":false}}
%---
%[output:928f14ba]
%   data: {"dataType":"text","outputData":{"text":"[15:29:29][INFO]  Unknown 1 -- high-resolution candidates ranked by isotope score:\n","truncated":false}}
%---
%[output:39cd01e1]
%   data: {"dataType":"text","outputData":{"text":"        Name         Formula     ExactMass    ppmError    IsoScore\n    _____________    ________    _________    ________    ________\n\n    \"AMPHETAMINE\"    \"C9H13N\"      135.1      0.68123     0.99957 \n\n","truncated":false}}
%---
%[output:724990e2]
%   data: {"dataType":"text","outputData":{"text":"[15:29:29][INFO]  --- A08 | Section 6: The full identification workflow  [Analytics L3] ---\n","truncated":false}}
%---
%[output:3f8b9517]
%   data: {"dataType":"text","outputData":{"text":"[15:29:29][INFO]  === Full identification workflow ===\n","truncated":false}}
%---
%[output:06f03e43]
%   data: {"dataType":"text","outputData":{"text":"[15:29:29][INFO]  Unknown 1:  true=AMPHETAMINE  predicted=AMPHETAMINE  [ CORRECT]\n[15:29:29][INFO]  Unknown 2:  true=FUROSEMIDE  predicted=FUROSEMIDE  [ CORRECT]\n[15:29:29][INFO]  Unknown 3:  true=MORPHINE  predicted=MORPHINE  [ CORRECT]\n[15:29:29][INFO]  Unknown 4:  true=CYPROHEPTADINE  predicted=CYPROHEPTADINE  [ CORRECT]\n[15:29:29][INFO]  Unknown 5:  true=CAFFEINE  predicted=CAFFEINE  [ CORRECT]\n","truncated":false}}
%---
%[output:732a420a]
%   data: {"dataType":"text","outputData":{"text":"    Unknown         TrueID            Predicted        ppmError    IsoScore    Correct\n    _______    ________________    ________________    ________    ________    _______\n\n       1       \"AMPHETAMINE\"       \"AMPHETAMINE\"        0.68123    0.99957      true  \n       2       \"FUROSEMIDE\"        \"FUROSEMIDE\"        0.053748    0.99982      true  \n       3       \"MORPHINE\"          \"MORPHINE\"            1.2995    0.99966      true  \n       4       \"CYPROHEPTADINE\"    \"CYPROHEPTADINE\"      1.8051    0.99963      true  \n       5       \"CAFFEINE\"          \"CAFFEINE\"           0.61124    0.99948      true  \n\n","truncated":false}}
%---
%[output:448661d1]
%   data: {"dataType":"text","outputData":{"text":"[15:29:29][INFO]  Identification accuracy: 5 \/ 5 = 100%\n","truncated":false}}
%---
%[output:525d87dc]
%   data: {"dataType":"text","outputData":{"text":"[15:29:29][INFO]  --- A08 | Local functions  [Analytics L3] ---\n","truncated":false}}
%---
