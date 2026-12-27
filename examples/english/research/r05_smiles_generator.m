%[text] # R05: Molecular language model -- SMILES generation
%[text] EasyMolKit Research -- Layer 4
%[text] Story: generative molecular design has transformed early drug discovery research. Instead of screening millions of compounds from a fixed library, a generative model can propose completely new molecules that satisfy the target properties -- dramatically expanding the searchable chemical space.
%[text] **Key insight:** a SMILES string is literally a "language". Characters such as C, N, (, =, \# follow grammar rules (the SMILES grammar) that correspond to the syntax rules of natural language. This means that sequence models developed for text (LSTM, Transformer, GPT) can be applied directly to molecule generation.
%[text] **In this lesson you will:**
%[text] 1. Build a character vocabulary from the SMILES of 500 approved drugs (the 200 in fda_drugs.csv plus ChEMBL Phase-4 drugs).
%[text] 2. Build a bigram Markov chain: count the character-to-character transitions of the training data to make a transition probability table.
%[text] 3. Generate SMILES by table lookup (no training needed). The validity expected in the literature is ~20-35% -- the local accuracy is high. But the measured value in the setting of this lesson (500 training molecules, N=300 samples) is ~9%, lower than expected. See also the note in Section 8 for the measured values.
%[text] 4. Diagnose the failures of the Markov model: bracket mismatches and unclosed rings (these need a memory of more than 1 character -- the motivation for the LSTM).
%[text] 5. Encode the sequences and train a character-level LSTM that learns long-range dependencies by backpropagation through time.
%[text] 6. Generate SMILES with the LSTM and compare with the Markov baseline. \
%[text] For REINFORCE (policy-gradient RL fine-tuning for drug-likeness), see R06: r06\_reinforce.m (the Reinforcement Learning Toolbox is required).
%[text] Learning goals
%[text] - Understand SMILES as a formal language, and view LM training as learning a probabilistic model of chemical structures
%[text] - Build a bigram Markov chain from the training data (no gradient descent needed), and understand why inductive bias matters for small datasets
%[text] - Diagnose SMILES generation failures by structural error type (brackets, ring closures, valence) and relate them to the memory requirement
%[text] - Build and train a character-level LSTM with a custom training loop (backpropagation through time, BPTT)
%[text] - Implement autoregressive decoding with temperature sampling
%[text] - Master the 4 standard metrics of generative models: validity, diversity, novelty and property-distribution overlap
%[text] - Understand REINFORCE (Williams 1992) as a policy-gradient algorithm, and grasp the connection between RL and molecule generation (REINVENT) \[explained in detail in R06 r06\_reinforce.m\]
%[text] - Recognize the scaling problem: with a small corpus, memorization occurs rather than generalization -- production models use 10^6 to 10^7 molecules \
%[text] Prerequisites
%[text] - A05 (neural network property prediction) completed -- a custom DL loop
%[text] - Deep Learning Toolbox (dlnetwork, lstmLayer, adamupdate, dlfeval) \
%[text] Operating environment: the Deep Learning Toolbox is needed for Sections 7 to 9. Both MATLAB Online and Desktop are supported. No GPU needed. All the training completes on a recent CPU.
%[text] **Time required:** 45-90 minutes (the REINFORCE RL section of R06 r06\_reinforce.m takes an additional 30 to 60 minutes)
%[text] Data: `data/list/fda_drugs.csv` -- 200 FDA-approved drugs (ChEMBL, CC-BY-SA 3.0)
%[text] References: Gomez-Bombarelli R et al. (2018) Automatic chemical design using a data-driven continuous representation of molecules. ACS Cent Sci 4:268-276. doi:10.1021/acscentsci.7b00572 \[a pioneering paper on VAE-based SMILES generative models\]
%[text] Segler MHS et al. (2018) Generating focused molecule libraries for drug discovery with recurrent neural networks. ACS Cent Sci 4:120-131. doi:10.1021/acscentsci.7b00512 \[LSTM-based SMILES generation and transfer learning\]
%[text] Olivecrona M et al. (2017) Molecular de novo design through deep reinforcement learning. J Cheminform 9:48. doi:10.1186/s13321-017-0235-x \[REINVENT: REINFORCE for molecule generation -- the basis of Section 7\]
%[text] Williams RJ (1992) Simple statistical gradient-following algorithms for connectionist reinforcement learning. Mach Learn 8:229-256. doi:10.1007/BF00992696 \[the original paper of the REINFORCE algorithm\]
%[text] Brown N et al. (2019) GuacaMol: benchmarking models for de novo molecular design. J Chem Inf Model 59:1096-1108. doi:10.1021/acs.jcim.8b00839 \[validity / diversity / novelty / KL divergence metrics of generative models\]
%[text] Polykovskiy D et al. (2020) Molecular sets (MOSES): a benchmarking platform for molecular generation models. Front Pharmacol 11:565644. doi:10.3389/fphar.2020.565644 \[the MOSES benchmark: a standard evaluation protocol of generative models\]
%[text] Hochreiter S & Schmidhuber J (1997) Long short-term memory. Neural Comput 9:1735-1780. doi:10.1162/neco.1997.9.8.1735 \[the original LSTM paper\]
%[text] **How to run:** run one section at a time with Ctrl+Enter
%%
%[text] ## Section 0: Setup and configuration
%[text] Find the EasyMolKit root folder and move there, so the lesson runs from any folder.
emkStarts = string({pwd, fileparts(which("logInfo"))});
if matlab.desktop.editor.isEditorAvailable, emkStarts(end+1) = fileparts(matlab.desktop.editor.getActiveFilename); end
for d = emkStarts
    while ~isfolder(fullfile(d, "src", "+emk")) && d ~= fileparts(d), d = fileparts(d); end
    if isfolder(fullfile(d, "src", "+emk")), cd(d); break; end
end
addpath(genpath("src"));
logSection("R05", "Section 0: Setup and Configuration", "Research L4"); %[output:7579eb61]
rehash toolboxcache;   % flush package cache -- ensures newly added src/ files are visible
emk.setup.initPython(); %[output:4f38224b]
%[text] --- Check the available toolboxes ---
hasDL = license("test", "Neural_Network_Toolbox");
if ~hasDL
    error("emk:r05:missingToolbox", ...
        "The Deep Learning Toolbox is needed for Sections 7-9.");
end
logInfo("Toolboxes: Deep Learning=%d", hasDL); %[output:2d902e3f]
%[text] -----------------------------------------------------------------------
%[text] **Section 0a:** tunable parameters (change them here before running)
%[text] -----------------------------------------------------------------------
HIDDEN_SIZE   = 64;     % LSTM hidden units -- auto-scaled from CORPUS_TARGET below
DROPOUT_RATE  = 0.30;   % dropout probability
LEARN_RATE    = 8e-4;   % Adam initial learning rate -- auto-scaled from CORPUS_TARGET below
N_EPOCHS      = 150;    % number of SL training epochs
                        %   At 150 the plateau of the val loss becomes clear (the main teaching point);
                        %   it can be shortened to 20 for a smoke test
BATCH_SIZE    = 32;     % mini-batch size (must be at most n_train)
MAX_SEQ_LEN   = 100;    % maximum padded sequence length (including the START + END tokens; at 90, 4.5% of the corpus is truncated)
TEMPERATURE   = 0.85;   % sampling temperature -- auto-scaled from CORPUS_TARGET below
                        %   Lower it to 0.6-0.75 only after the validity stays above 20%
N_GENERATED   = 300;    % number of SMILES generated for evaluation
                        %   At 300 the binomial SE is ~2.6% (vs ~3.5% for 100), which allows a
                        %   reliable Markov vs LSTM comparison; with a maximum sequence length of 100, generation takes about 4.5 minutes
CORPUS_TARGET = 500;    % number of training target molecules
                        %   200: local CSV only (no network needed; ~1 minute)
                        %   500: local CSV + ChEMBL Phase-4 fetch (about 50 seconds the first time; about 5 minutes in total)
                        %        --> Markov ~9%, LSTM ~5% (one measured run): the contrast is the teaching point
                        %   Change to 200 when the network is unstable
AUGMENT_FACTOR = 1;     % set to 1: at this data scale, augmentation only adds noise
%[text] Automatic scaling of the architecture with the corpus size.
%[text] **HIDDEN_SIZE depends on the corpus size:** 64 for 200 molecules, 128 for 500 or more (as in the code below).
%[text] **Measured in this lesson (500 molecules, HIDDEN=128):** 79,621 parameters, param/token ratio 4.39. The ratio is above 1 (overparameterized), yet the validation loss plateaus early, which shows underfitting rather than memorization (see the note in Section 7).
%[text] **About the rule of thumb:** the guideline "keep the param/token ratio at 3-6x" has no confirmed source. Print the ratio and judge by the loss curves.
EMBED_DIM = 16;    % embedding projection: VOCAB_SIZE -> EMBED_DIM -> LSTM
                   % For one-hot input, fullyConnectedLayer(EMBED_DIM) acts as a learned
                   % character embedding.  Even EMBED_DIM < VOCAB_SIZE forces the model
                   % to group similar characters (atoms, bonds, brackets) -- improving
                   % gradient flow and reducing the vocab-size mismatch between input
                   % dimension (37) and hidden dimension (64/128).
if CORPUS_TARGET >= 500
    HIDDEN_SIZE = 128;     % 128 hidden units for 500 mol corpus
    N_EPOCHS    = 150;
    TEMPERATURE = 0.80;
end
if CORPUS_TARGET >= 1000
    HIDDEN_SIZE = 256;
    N_EPOCHS    = 100;
    TEMPERATURE = 0.75;
end
%[text] Gradient clipping threshold (L2 norm per tensor; 1.0 stabilizes the LSTM)
GRAD_CLIP_NORM = 1.0;
%[text] Special token characters (they must never appear in a SMILES string)
START_TOKEN = "^";
END_TOKEN   = "$";
PAD_TOKEN   = "_";
logInfo("R05: setup complete (HIDDEN=%d  EPOCHS=%d  TEMP=%.2f  AUG=%dx)", ... %[output:group:4b7fa126] %[output:399c9744]
    HIDDEN_SIZE, N_EPOCHS, TEMPERATURE, AUGMENT_FACTOR); %[output:group:4b7fa126] %[output:399c9744]
%[text] Warm up Python/RDKit
mol_warmup = emk.mol.fromSmiles("C");
clear mol_warmup;
%%
%[text] ## Section 1: Load the SMILES corpus
logSection("R05", "Section 1: Load SMILES Corpus", "Research L4"); %[output:71cddbc4]
%[text] **Concept:** SMILES as a language. SMILES (Simplified Molecular Input Line Entry System) represents a molecular structure as a compact ASCII string. Atoms, bonds, rings and stereocenters correspond to 1 or 2 characters each according to a formal grammar. A canonical SMILES has a unique representation, and non-canonical SMILES can describe the same molecule in several ways.
%[text] Because SMILES follows a formal grammar, a language model trained on SMILES can: (a) generate syntactically valid strings; (b) implicitly encode chemical rules (ring-closure balance, valence); (c) interpolate between the molecular structures in "chemical space".
%[text] **Corpus:** the 200 drugs of fda_drugs.csv plus ChEMBL Phase-4 approved drugs, 500 molecules in total (CORPUS_TARGET = 500). It is an intentionally small dataset: the training finishes in a few minutes on a CPU, and the loss plateau can be seen directly (the main teaching point). Production models (REINVENT, MolGPT) are trained on 10^6--10^7 molecules from ZINC/ChEMBL.
%[text] ---- Multi-source corpus loading ----
%[text] **Source priority** (after deduplication, truncated to `CORPUS_TARGET`):
%[text] - `CORPUS_TARGET <= 200`: fda\_drugs.csv only (200 curated FDA drugs)
%[text] - `CORPUS_TARGET 201-500`: fda\_drugs.csv + ChEMBL Phase-4 approved drugs only (everyday\_chemicals / forensic\_challenge are intentionally excluded: a mixed domain lowers the model quality at a small N -- a consistent SMILES grammar cannot be learned from heterogeneous sources)
%[text] - `CORPUS_TARGET > 500`: all the local CSVs + ChEMBL \
smilesCombined = strings(0, 1);
t1 = readtable("data/list/fda_drugs.csv", TextType="string");
smilesCombined = [smilesCombined; t1.SMILES];
logInfo("Local fda_drugs.csv:          %d rows", height(t1)); %[output:10bd883b]
if CORPUS_TARGET > 500 %[output:group:0b54a15a]
    % mix in heterogeneous sources only at a large N
    t2 = readtable("data/list/everyday_chemicals.csv", TextType="string");
    smilesCombined = [smilesCombined; t2.SMILES];
    logInfo("Local everyday_chemicals.csv: %d rows added", height(t2));
    t3 = readtable("data/list/forensic_challenge.csv", TextType="string");
    smilesCombined = [smilesCombined; t3.SMILES];
    logInfo("Local forensic_challenge.csv: %d rows added", height(t3));
elseif CORPUS_TARGET > height(t1)
    logInfo("Corpus 201-500: using only FDA drugs + ChEMBL approved drugs"); %[output:3589f364]
    logInfo("  (everyday/forensic excluded -- mixing domains degrades the model at a small N)"); %[output:8bd1de8b]
end %[output:group:0b54a15a]
logInfo("Local corpus: %d SMILES (before the ChEMBL fetch)", numel(smilesCombined)); %[output:037be977]
CHEMBL_CACHE = "data/list/chembl_extended.csv";
if CORPUS_TARGET > numel(smilesCombined) %[output:group:3fc128ae]
    nFetch = CORPUS_TARGET - numel(smilesCombined);
    cacheInsufficient = false;
    if isfile(CHEMBL_CACHE)
        cacheT = readtable(CHEMBL_CACHE, TextType="string");
        useN   = min(height(cacheT), nFetch + 150);  % extra window for the deduplication loss
        if height(cacheT) < nFetch + 100
            % the cache is too small (for example a previous run fetched fewer than needed)
            logWarn("The ChEMBL cache has only %d rows. ~%d rows are needed. Fetching again ...", ...
                height(cacheT), nFetch + 150);
            cacheInsufficient = true;
        else
            logInfo("ChEMBL cache hit: loaded %d / %d rows", useN, height(cacheT)); %[output:80ad379b]
            smilesCombined = [smilesCombined; cacheT.SMILES(1:useN)];
        end
    end
    if ~isfile(CHEMBL_CACHE) || cacheInsufficient
        logInfo("Fetching ~%d SMILES from ChEMBL (~50 seconds the first time) ...", nFetch);
        BASE_URL_C  = "https://www.ebi.ac.uk/chembl/api/data/molecule.json";
        FILTER_C    = "max_phase=4&molecule_type=Small+molecule&withdrawn_flag=0";
        PAGE_SIZE_C = 100;
        opts_c      = weboptions("Timeout", 30, "ContentType", "json");
        fetchedSmiles = strings(0, 1);
        offset_c = 200;   % skip the 200 that overlap with fda_drugs.csv
        nWant    = nFetch + 150;  % a generous buffer to secure enough after deduplication
        while numel(fetchedSmiles) < nWant
            lim_c = min(PAGE_SIZE_C, nWant - numel(fetchedSmiles));
            url_c = sprintf("%s?%s&limit=%d&offset=%d", BASE_URL_C, FILTER_C, lim_c, offset_c);
            try
                data_c = webread(url_c, opts_c);
            catch ME
                logWarn("The ChEMBL fetch stopped at offset=%d: %s", offset_c, ME.message);
                break;
            end
            mols_c = data_c.molecules;
            if isempty(mols_c); break; end
            for ki = 1:numel(mols_c)
                m = mols_c(ki);
                if isstruct(m.molecule_structures) && ...
                        isfield(m.molecule_structures, "canonical_smiles") && ...
                        strlength(string(m.molecule_structures.canonical_smiles)) > 0
                    fetchedSmiles(end+1) = string(m.molecule_structures.canonical_smiles); %#ok<AGROW>
                end
            end
            logInfo("  ChEMBL offset=%d -> %d fetched", offset_c, numel(fetchedSmiles));
            offset_c = offset_c + numel(mols_c);
            pause(0.3);
            if numel(mols_c) < lim_c; break; end
        end
        if ~isempty(fetchedSmiles)
            [~, ~] = mkdir(fileparts(CHEMBL_CACHE));
            writetable(array2table(fetchedSmiles(:), 'VariableNames', {'SMILES'}), CHEMBL_CACHE);
            logInfo("Cached %d ChEMBL SMILES -> %s", numel(fetchedSmiles), CHEMBL_CACHE);
            smilesCombined = [smilesCombined; fetchedSmiles(:)];
        else
            logWarn("The ChEMBL fetch returned 0 SMILES -- check the network. Using only the local data.");
        end
    end
end %[output:group:3fc128ae]
%[text] After deduplication, truncate to CORPUS\_TARGET
smilesCombined = unique(smilesCombined);
logInfo("After deduplication: %d unique SMILES", numel(smilesCombined)); %[output:187dbf08]
if numel(smilesCombined) > CORPUS_TARGET
    smilesCombined = smilesCombined(1:CORPUS_TARGET);
end
logInfo("Training corpus: %d (target=%d)", numel(smilesCombined), CORPUS_TARGET); %[output:82d0af4a]
%[text] Validate the SMILES with RDKit
validMask = false(numel(smilesCombined), 1);
for k = 1:numel(smilesCombined) %[output:group:757e2876]
    try
        validMask(k) = emk.mol.isValid(smilesCombined(k));
    catch
        validMask(k) = false;
    end
    logProgress(k, numel(smilesCombined), "Validating SMILES"); %[output:95c57484]
end %[output:group:757e2876]
smilesAll = smilesCombined(validMask);
N_MOLS    = numel(smilesAll);
logInfo("Valid SMILES: %d / %d", N_MOLS, numel(smilesCombined)); %[output:7479bad4]
%[text] Character length distribution
lengths = cellfun(@strlength, cellstr(smilesAll));
logInfo("SMILES length: min=%d  median=%.0f  max=%d  mean=%.1f", ... %[output:group:3d189476] %[output:835ae760]
    min(lengths), median(lengths), max(lengths), mean(lengths)); %[output:group:3d189476] %[output:835ae760]
pctTruncated = 100 * mean(lengths > MAX_SEQ_LEN - 2);
logInfo("Truncated sequences (> %d characters): %.1f%%", MAX_SEQ_LEN-2, pctTruncated); %[output:70299144]
figure("Name", "R05 SMILES length distribution"); %[output:9d460a4a]
histogram(lengths, 20, FaceColor=[0.2 0.5 0.8]); %[output:9d460a4a]
xlabel("SMILES length (characters)"); ylabel("Count"); %[output:9d460a4a]
title(sprintf("Distribution of SMILES length (N=%d)", N_MOLS)); %[output:9d460a4a]
xline(MAX_SEQ_LEN - 2, "r--", "Maximum sequence length", LabelHorizontalAlignment="left"); %[output:9d460a4a]
grid on; %[output:9d460a4a]
%[text] --- SMILES Enumeration Data Augmentation (Bjerrum 2017: arXiv:1703.07076) ---
%[text] Save canonical SMILES set BEFORE augmentation.
%[text] - Used for novelty checks (Sections 4, 9): avoids inflating novelty by treating non-canonical duplicates as novel molecules.
%[text] - Used for property distribution plots (Section 9): reflects original data. \
smilesOriginal = smilesAll;
N_MOLS_ORIG    = N_MOLS;
if AUGMENT_FACTOR > 1 %[output:group:9c08c46f]
    logInfo("Augmenting corpus: %d mol x up to %d random SMILES ...", N_MOLS, AUGMENT_FACTOR);
    aug_mods = emk.util.rdkitModule();  % cached; no extra IPC cost
    augBuf = strings(0, 1);
    for k = 1:N_MOLS_ORIG
        mol_k = emk.mol.fromSmiles(smilesAll(k));
        rands = strings(AUGMENT_FACTOR, 1);
        for ri = 1:AUGMENT_FACTOR
            try
                rands(ri) = string(aug_mods.Chem.MolToSmiles(mol_k, ...
                    pyargs("canonical", false, "doRandom", true)));
            catch
                rands(ri) = smilesAll(k);  % on error, fall back to the canonical SMILES
            end
        end
        augBuf = [augBuf; unique(rands)]; %#ok<AGROW>
        logProgress(k, N_MOLS_ORIG, "Augmenting SMILES");
    end
    augBuf  = unique(augBuf);
    augBuf  = augBuf(~ismember(augBuf, smilesAll));  % remove the duplicates of the canonical SMILES
    smilesAll = [smilesAll; augBuf];
    N_MOLS    = numel(smilesAll);
    logInfo("Corpus after augmentation: %d sequences (%.1fx)", N_MOLS, N_MOLS / N_MOLS_ORIG);
else
    logInfo("AUGMENT_FACTOR=1: augmentation disabled (corpus = %d unique SMILES)", N_MOLS); %[output:07e238a9]
end %[output:group:9c08c46f]
%%
%[text] ## Section 2: Build the character vocabulary
logSection("R05", "Section 2: Character Vocabulary", "Research L4"); %[output:8ed044e2]
%[text] **Concept:** tokenization and special tokens. In a character-level language model, each distinct character in the corpus becomes one vocabulary token. The vocabulary also contains 3 special tokens that never appear in a SMILES string:
%[text] - `START` (`"^"`): added at the start of every sequence. The seed of generation
%[text] - `END` (`"$"`): added at the end to mark that the molecule is complete. Training stops the loss at this position
%[text] - `PAD` (`"_"`): fills the part after the real end of the sequence so that a fixed-length matrix can be made in a mini-batch. PAD positions are masked from the loss function \
%[text] **Note:** Cl and Br are replaced with 1-character placeholders (L and R) before building the vocabulary. In a pure character level, 'l' and 'r' would be sampled after any token and generate meaningless sequences. The output of generateSmiles converts L-\>Cl and R-\>Br back.
%[text] **Preprocessing:** replace the 2-character atoms with single-character placeholders. L = Cl (chlorine), R = Br (bromine).
smilesProc = strrep(strrep(smilesAll, "Cl", "L"), "Br", "R");
%[text] num2cell converts a 1xM char row into a 1xM cell of single-character elements.
%[text] It can be horzcat-ed with the 1x3 specialChars row cell.
allCharsCell = num2cell(unique(char(strjoin(smilesProc, ""))));
specialChars  = {char(PAD_TOKEN), char(START_TOKEN), char(END_TOKEN)};
inSpecial     = cellfun(@(c) any(strcmp(c, specialChars)), allCharsCell);
vocabChars    = [specialChars, sort(allCharsCell(~inSpecial))];
VOCAB_SIZE    = numel(vocabChars);
%[text] Warn about characters outside the SMILES token set.
%[text] char(92) = backslash ('\\'). Avoids a JSON escape problem.
%[text] 'a' = the aromatic wildcard atom used in some ChEMBL canonical SMILES. It is valid in RDKit.
SMILES_ALLOWED = {'B','C','N','O','P','S','F','I','L','R', ...
    'a','b','c','n','o','p','s', ...
    '#','=','-','+','.', ...
    '(',')', '[',']', ...
    '0','1','2','3','4','5','6','7','8','9', ...
    '@','/', char(92), '%','H'};
unexpectedChars = vocabChars(~ismember(vocabChars, [specialChars, SMILES_ALLOWED]));
if ~isempty(unexpectedChars) %[output:group:7bd1adf1]
    logWarn("The vocabulary contains unexpected characters: [%s] -- the generation quality may drop.", ... %[output:51c74b06]
        strjoin(string(unexpectedChars), " ")); %[output:51c74b06]
end %[output:group:7bd1adf1]
char2idx = containers.Map(vocabChars, num2cell(1:VOCAB_SIZE));
idx2char  = containers.Map(num2cell(1:VOCAB_SIZE), vocabChars);
PAD_IDX   = char2idx(char(PAD_TOKEN));
START_IDX = char2idx(char(START_TOKEN));
END_IDX   = char2idx(char(END_TOKEN));
logInfo("Vocabulary size: %d characters", VOCAB_SIZE); %[output:4b690a48]
logInfo("Special tokens: PAD=%d  START=%d  END=%d", PAD_IDX, START_IDX, END_IDX); %[output:15cec398]
%%
%[text] ## Section 3: Bigram Markov chain -- a simple generation baseline
logSection("R05", "Section 3: Bigram Markov Chain -- A Simple Generative Baseline", "Research L4"); %[output:494254ba]
%[text] **Concept:** n-gram language model. Before deep learning, sequence generation relied on n-gram models. A bigram (n=2) model estimates: P(c\_t | c\_{t-1}) = count(c\_{t-1}, c\_t) / count(c\_{t-1}) -- the probability of each character depends only on the immediately preceding 1 character.
%[text] For SMILES generation it is surprisingly effective even with small data: there are many local transitions with few chemical constraints:
%[text] - after '(' an atom (C, N, O, S, ...) almost always follows
%[text] - after '=' or '\#' an atom always follows (bond order descriptors)
%[text] - after '\[' an element symbol always follows (bracket atom notation). These local patterns can be learned from even ~200 molecules. \
%[text] **Implementation:**
%[text] 1. For every bigram (c\_{t-1}, c\_t) in each training sequence, add 1 to transCount(c\_{t-1}, c\_t).
%[text] 2. Avoid zero probabilities with Laplace smoothing (alpha=0.1).
%[text] 3. Normalize each row to get the probability distribution.
%[text] 4. Generation: sample START and repeat with transProb(current, :). \
%[text] **Expected performance compared with the LSTM (Section 7-8):**
%[text] - **Markov:** no training needed, counting + 3 grammar rules; ~20-35% validity expected from the literature, ~9% measured in this lesson
%[text] - **LSTM:** trained in ~60 seconds on 200 molecules; ~5-15% validity (underfit on small data) \
%[text] Note: 2 additional grammar rules (the 2c ring-depth guard and the 'a' wildcard block) are needed. Without them the validity of the Markov model is 0% because of the accumulation of rings.
%[text] Build the bigram transition count matrix from the training SMILES.
%[text] Use smilesProc (the preprocessing is finished in Section 2).
transCount = zeros(VOCAB_SIZE, VOCAB_SIZE, "double");
for mk = 1:N_MOLS
    s = char(smilesProc(mk));
    % encode the sequence: START + characters + END
    nChar  = numel(s);
    idxSeq = zeros(1, nChar + 2);
    idxSeq(1) = START_IDX;
    for ci = 1:nChar
        if isKey(char2idx, s(ci))
            idxSeq(ci + 1) = char2idx(s(ci));
        else
            idxSeq(ci + 1) = PAD_IDX;   % unknown character -> PAD
        end
    end
    idxSeq(end) = END_IDX;
    % count all the consecutive pairs
    for ti = 1:numel(idxSeq) - 1
        c1 = idxSeq(ti);
        c2 = idxSeq(ti + 1);
        if c1 >= 1 && c1 <= VOCAB_SIZE && c2 >= 1 && c2 <= VOCAB_SIZE
            transCount(c1, c2) = transCount(c1, c2) + 1;
        end
    end
end
%[text] **Laplace smoothing:** add an alpha pseudo-count to each cell.
%[text] PAD is a terminal absorbing state -- a self-loop, with no forward transitions.
LAPLACE_ALPHA    = 0.1;
transCountSmooth = transCount + LAPLACE_ALPHA;
transCountSmooth(PAD_IDX, :)          = 0;   % PAD does not transition
transCountSmooth(PAD_IDX, PAD_IDX)    = 1;   % absorbing state for the normalization
%[text] Normalize the rows to get the probability distribution.
rowSums   = sum(transCountSmooth, 2);
rowSums(rowSums == 0) = 1;          % guard against all-zero rows
transProb = transCountSmooth ./ rowSums;
logInfo("Markov model built: %dx%d transition table (from %d SMILES, %d bigrams)", ... %[output:group:2d239311] %[output:2813894b]
    VOCAB_SIZE, VOCAB_SIZE, N_MOLS, round(sum(transCount(:)))); %[output:group:2d239311] %[output:2813894b]
%[text] Visualize the transition heatmap of the main SMILES characters.
HEAT_CHARS = {'C','N','O','S','F','(',')','+','-','1','2','3','=','#','[',']'};
heatIdx = zeros(1, numel(HEAT_CHARS));  heatN = 0;
for hi = 1:numel(HEAT_CHARS)
    if isKey(char2idx, HEAT_CHARS{hi})
        heatN = heatN + 1;
        heatIdx(heatN) = char2idx(HEAT_CHARS{hi});
    end
end
heatIdx    = heatIdx(1:heatN);
heatLabels = cellfun(@(i) idx2char(i), num2cell(heatIdx), UniformOutput=false);
subMatrix  = transProb(heatIdx, heatIdx);
figure("Name", "R05 Bigram transition probabilities"); %[output:2015cf0c]
imagesc(subMatrix); %[output:2015cf0c]
colormap("hot");  colorbar; %[output:2015cf0c]
xticks(1:heatN);  xticklabels(heatLabels);  xtickangle(45); %[output:2015cf0c]
yticks(1:heatN);  yticklabels(heatLabels); %[output:2015cf0c]
xlabel("Next character");  ylabel("Current character"); %[output:2015cf0c]
title(sprintf("Bigram transition probabilities (top %d characters)", heatN)); %[output:2015cf0c]
%%
%[text] ## Section 4: Generation and evaluation with the Markov model
logSection("R05", "Section 4: Generate with Markov Model and Evaluate", "Research L4"); %[output:31138164]
%[text] **Concept:** the GuacaMol / MOSES evaluation protocol. The 3 standard metrics of a molecule generation model (Brown et al. 2019, Polykovskiy et al. 2020):
%[text] - Validity = the fraction of generated SMILES that RDKit can parse
%[text] - Diversity = the fraction of structurally different valid SMILES
%[text] - Novelty = the fraction of unique valid SMILES that are not in the training set \
%[text] **Production targets:** validity \>90%, diversity \>85%, novelty \>60%. The validity of the Markov baseline is ~20-35% as expected from the literature and ~9% as measured in this lesson -- good for a counting model with zero training time, but far below the production targets. Sections 7-8 show why the LSTM also falls short on small data.
N_MARKOV = N_GENERATED;   % the same count for a direct comparison with the LSTM
logInfo("Generating %d SMILES with the bigram Markov model ...", N_MARKOV); %[output:7023eb58]
markovSmiles = strings(N_MARKOV, 1);
for mg = 1:N_MARKOV %[output:group:89a6570b]
    markovSmiles(mg) = generateSmilesMarkov(transProb, START_IDX, END_IDX, ...
        PAD_IDX, VOCAB_SIZE, MAX_SEQ_LEN, TEMPERATURE, idx2char, char2idx);
    logProgress(mg, N_MARKOV, "Generating (Markov)"); %[output:4ec7ef71]
end %[output:group:89a6570b]
%[text] Validate with RDKit
logInfo("Validating the Markov SMILES with RDKit ..."); %[output:381c414f]
markovValid = false(N_MARKOV, 1);
for mg = 1:N_MARKOV %[output:group:023d1b6f]
    try
        if strlength(markovSmiles(mg)) > 0
            markovValid(mg) = emk.mol.isValid(markovSmiles(mg));
        end
    catch
        markovValid(mg) = false;
    end
    logProgress(mg, N_MARKOV, "Validating (Markov)"); %[output:11e73f6e]
end %[output:group:023d1b6f]
nMValid  = sum(markovValid);
mValidSm = markovSmiles(markovValid);
nMUnique = numel(unique(mValidSm));
nMNovel  = sum(~ismember(mValidSm, smilesOriginal));  % novelty against the training set of canonical SMILES
logInfo("=== Markov baseline results (%d generated) ===", N_MARKOV); %[output:0b53022d]
logInfo("  Validity:   %d/%d  (%.1f%%)", nMValid, N_MARKOV, 100*nMValid/N_MARKOV); %[output:7e1d7e8d]
logInfo("  Diversity: %d/%d  (%.1f%%)", nMUnique, max(nMValid,1), ... %[output:group:66102b8b] %[output:8e5ede41]
    100*nMUnique/max(nMValid,1)); %[output:group:66102b8b] %[output:8e5ede41]
logInfo("  Novelty:    %d/%d  (%.1f%%)", nMNovel, max(nMValid,1), ... %[output:group:1b9f169d] %[output:3d29fb52]
    100*nMNovel/max(nMValid,1)); %[output:group:1b9f169d] %[output:3d29fb52]
logInfo("  (production targets: validity>90%%  diversity>85%%  novelty>60%%)"); %[output:19a51421]
%[text] Show sample Markov SMILES for diagnosis regardless of the validity
logInfo("Sample Markov SMILES (first 5):"); %[output:53b1f983]
for mg_s = 1:min(5, N_MARKOV) %[output:group:8f47e96a]
    logInfo("  [%2d] %s", mg_s, markovSmiles(mg_s)); %[output:20045b39]
end %[output:group:8f47e96a]
if nMValid > 0 %[output:group:411173f4]
    logInfo("First %d valid Markov SMILES:", min(5, nMValid)); %[output:46bbeb36]
    for mg = 1:min(5, nMValid)
        logInfo("  [%2d] %s", mg, mValidSm(mg)); %[output:5aa3bc5c]
    end
end %[output:group:411173f4]
%%
%[text] ## Section 5: Limits of the Markov chain -- the motivation for the LSTM
logSection("R05", "Section 5: Limits of the Markov Chain -- Motivation for LSTM", "Research L4"); %[output:740c2668]
%[text] **Concept:** the long-range dependency problem. The Markov model achieves a good local accuracy (correct atom-to-atom transitions), but fails systematically on structural constraints that span more than 1 character:
%[text] 1. Bracket matching (branch notation). The SMILES of a drug has nested branches: CC(=O)O (acetic acid) has to close the '(' 2 characters later. A bigram model cannot "remember" that a branch is open -- it only knows the immediately preceding 1 character. Grammar rule 4 (block END while a bracket is open) helps, but a branch can also close at an illegal position.
%[text] 2. Ring-closure bond matching. 'C1CCCCC1' (cyclohexane) requires: (a) open the ring bond with the digit 1 after the first C; (b) generate exactly 5 atoms; (c) close the ring bond by reusing the digit 1. This "memory" spans 7 characters -- far beyond the limit of a Markov model.
%[text] 3. Valence consistency. Carbon always forms 4 bonds. A bigram cannot count how many bonds the current carbon has formed with the tokens so far.
%[text] 4. The aromatic wildcard 'a' (a vocabulary-specific problem). Some ChEMBL canonical SMILES use 'a' as an aromatic atom wildcard. When 'a' is in the training vocabulary, a bigram model learns to place it as the next character in many contexts, most of which are invalid. Grammar rule 6 (extended) bans 'a' completely.
%[text] 5. Accumulation of ring bonds. The SMILES of a drug frequently use the ring-closure digits 1 and 6. A Markov model learns that digits follow one another in complex fused ring systems. Without a ring-depth limit, 5 or 6 unclosed ring bonds accumulate and cannot all be closed within the 3-token forced-closure window of rule 5. Grammar rule 2c restricts the opening of a new ring when 3 ring bonds are already open. \
%[text] **Solution:** the LSTM (Hochreiter & Schmidhuber 1997) keeps a hidden state h\_t that accumulates context over any distance. With ~10,000+ molecules, an LSTM can implicitly count open brackets and ring bonds in the hidden state (validity \>90%).
%[text] **Key insight:** Markov works at 200 molecules -- bigram counts are data-efficient. The LSTM fails at 500 molecules -- learning long-range patterns by BPTT needs many more samples. Production LMs (MolGPT, ChemGPT) use 1 to 10 million molecules.
%[text] Analyze the failure modes of the Markov-generated SMILES
markovInvalid = markovSmiles(~markovValid);
logInfo("Markov failure analysis (%d invalid / %d generated):", ... %[output:group:79010f75] %[output:3ace98d1]
    numel(markovInvalid), N_MARKOV); %[output:group:79010f75] %[output:3ace98d1]
if numel(markovInvalid) > 0 %[output:group:15f0a2fa]
    nParenErr   = sum(cellfun(@(s) count(char(s), '(') ~= count(char(s), ')'), ...
        cellstr(markovInvalid)));
    nBracketErr = sum(cellfun(@(s) count(char(s), '[') ~= count(char(s), ']'), ...
        cellstr(markovInvalid)));
    % ring-closure mismatch: a digit that appears an odd number of times is left open without being closed (or the reverse).
    nRingErr = sum(cellfun(@(s) any(arrayfun(@(d) mod(count(char(s), char('0'+d)), 2) ~= 0, 1:9)), ...
        cellstr(markovInvalid)));
    nOtherErr = numel(markovInvalid) - nParenErr - nBracketErr - nRingErr;
    logInfo("  Parenthesis mismatch '()':  %d / %d  (%.0f%%)", ... %[output:2465137b]
        nParenErr,   numel(markovInvalid), 100*nParenErr/numel(markovInvalid)); %[output:2465137b]
    logInfo("  Square bracket mismatch '[]':     %d / %d  (%.0f%%)", ... %[output:5d1f7bff]
        nBracketErr, numel(markovInvalid), 100*nBracketErr/numel(markovInvalid)); %[output:5d1f7bff]
    logInfo("  Ring-closure digit mismatch:  %d / %d  (%.0f%%)", ... %[output:83b570aa]
        nRingErr,    numel(markovInvalid), 100*nRingErr/numel(markovInvalid)); %[output:83b570aa]
    logInfo("  Other (valence/atom/invalid): %d / %d  (%.0f%%)", ... %[output:74d3166e]
        max(nOtherErr,0), numel(markovInvalid), 100*max(nOtherErr,0)/numel(markovInvalid)); %[output:74d3166e]
end %[output:group:15f0a2fa]
logInfo("Next step: build the LSTM character language model in Sections 6-8."); %[output:274c5d0d]
%%
%[text] ## Section 6: Encoding, padding and data split
logSection("R05", "Section 6: Encode, Pad, and Split", "Research L4"); %[output:86e80e95]
%[text] **Concept:** the objective function of a causal language model. Training a character-level language model is a "next-token prediction" task. For each sequence c\_1 c\_2 ... c\_T:
%[text] - **Input:** `[START c_1 c_2 ... c_{T-1}]` (length T)
%[text] - **Target:** `[c_1 c_2 c_3 ... c_T END]` (length T) \
%[text] At each position t, the model sees the characters 1..t and predicts t+1. This "teacher forcing" is equivalent to the log-likelihood objective: L = - sum\_t log P(c\_{t+1} | c\_1..c\_t).
%[text] Padding extends all the sequences to MAX\_SEQ\_LEN with the PAD token. The loss function masks the PAD positions so that they do not contribute to the gradient.
encodedSeqs = cell(N_MOLS, 1);
for k = 1:N_MOLS
    s    = char(smilesProc(k));                % use the L/R placeholder form for the vocabulary lookup
    s    = s(1:min(end, MAX_SEQ_LEN - 2));     % truncate if necessary
    idxs = arrayfun(@(c) char2idx(char(c)), s);
    encodedSeqs{k} = [START_IDX, idxs, END_IDX];
end
seqLengths = cellfun(@numel, encodedSeqs);
MAX_T      = max(seqLengths);
%[text] **Pad to MAX\_T:** seqMatrix is \[N x MAX\_T\]
seqMatrix = ones(N_MOLS, MAX_T, "single") * PAD_IDX;
for k = 1:N_MOLS
    L = seqLengths(k);
    seqMatrix(k, 1:L) = single(encodedSeqs{k});
end
%[text] Input / target shift
X_seqMat = seqMatrix(:, 1:end-1);   % [N x SEQ_LEN]  input
Y_seqMat = seqMatrix(:, 2:end);     % [N x SEQ_LEN]  target (shifted by 1 token)
SEQ_LEN  = size(X_seqMat, 2);
logInfo("Sequence matrix: %d x %d  (vocabulary=%d)", N_MOLS, SEQ_LEN, VOCAB_SIZE); %[output:2f3f4954]
%[text] 80/20 train / validation split
rng(42);
perm    = randperm(N_MOLS);
n_train = round(0.8 * N_MOLS);
trainIdx = perm(1:n_train);
valIdx   = perm(n_train+1:end);
X_train = X_seqMat(trainIdx, :);
Y_train = Y_seqMat(trainIdx, :);
X_val   = X_seqMat(valIdx, :);
Y_val   = Y_seqMat(valIdx, :);
logInfo("Split: %d train / %d validation", n_train, N_MOLS - n_train); %[output:8455a263]
%%
%[text] ## Section 7: Define and train the character-level LSTM
logSection("R05", "Section 7: Define and Train Character-Level LSTM", "Research L4"); %[output:3b70d470]
%[text] **Concept:** BPTT (backpropagation through time). The LSTM processes the sequence from left to right and accumulates context in the hidden state h\_t and the cell state c\_t. During training, BPTT unrolls the LSTM into T time steps and computes the gradient through all the steps.
%[text] Architecture (character-level SMILES LM):
%[text] - `[VOCAB_SIZE x T x B]` (one-hot)
%[text] - `lstmLayer(HIDDEN_SIZE, OutputMode="sequence")` -- outputs h\_t at each t: `[HIDDEN_SIZE x T x B]`
%[text] - `dropoutLayer(DROPOUT_RATE)`
%[text] - `fullyConnectedLayer(VOCAB_SIZE)`
%[text] - `softmaxLayer`
%[text] - `[VOCAB_SIZE x T x B]` (next-token probability distribution) \
%[text] **Loss:** masked cross-entropy -- the PAD positions are excluded from the mean.
%[text] **Warning:** when there are only ~n\_train training samples (~400 for a corpus of 500 molecules), this model shows a minimal train/validation gap (observed: ~0.02 at 150 epochs). The SMILES of FDA drugs have MW 3-2000+ and highly heterogeneous ring systems, so the LSTM converges to a uniform character distribution rather than memorizing the training sequences -- this is underfitting, not overfitting. The key lesson: overparameterization (param/token \> 1) does not always guarantee overfitting when the data distribution is highly diverse.
%[text] **Architecture:** one-hot(V) -\> Embed(EMBED\_DIM) -\> LSTM(HIDDEN) -\> Dropout -\> FC(V) -\> Softmax
%[text] The embedding FC (VOCAB\_SIZE -\> EMBED\_DIM) works as a learned character embedding:
%[text] - groups similar characters (atoms C/N/O, aromatic c/n/o, bond characters) in a dense space
%[text] - better gradient flow: the LSTM receives a dense EMBED\_DIM vector instead of a sparse 37-dimensional one-hot
%[text] - net effect: it can learn that 'C' and 'c' are similar (both carbon) \
layers = [
    sequenceInputLayer(VOCAB_SIZE, Name="input")
    fullyConnectedLayer(EMBED_DIM, Name="embed")    % learned character embedding (no activation)
    lstmLayer(HIDDEN_SIZE, OutputMode="sequence", Name="lstm1")
    dropoutLayer(DROPOUT_RATE, Name="drop")
    fullyConnectedLayer(VOCAB_SIZE, Name="fc")
    softmaxLayer(Name="softmax")
];
net = dlnetwork(layers);
nParams = sum(cellfun(@numel, net.Learnables.Value));
logInfo("Network: Embed(%d->%d) + LSTM(%d) + FC -> softmax  |  parameters: %d", ... %[output:group:5b87a88e] %[output:7e50057f]
    VOCAB_SIZE, EMBED_DIM, HIDDEN_SIZE, nParams); %[output:group:5b87a88e] %[output:7e50057f]
logInfo("Training-token-to-parameter ratio: %.2f  (>1 => overparameterized)", ... %[output:group:40cca102] %[output:0efb7c30]
    nParams / (n_train * mean(seqLengths))); %[output:group:40cca102] %[output:0efb7c30]
%[text] --- Custom training loop ---
numBatches   = ceil(n_train / BATCH_SIZE);
avgG_sl      = [];
avgSqG_sl    = [];
iter_sl      = 0;
trainLossLog = zeros(N_EPOCHS, 1);
valLossLog   = zeros(N_EPOCHS, 1);
for epoch = 1:N_EPOCHS %[output:group:212cbc0f]
    % shuffle the training order at each epoch
    perm_e = randperm(n_train);
    X_shuf = X_train(perm_e, :);
    Y_shuf = Y_train(perm_e, :);
    epochLoss = 0;
    for b = 1:numBatches
        i1 = (b-1)*BATCH_SIZE + 1;
        i2 = min(b*BATCH_SIZE, n_train);
        Xb = X_shuf(i1:i2, :);   % [B x T]
        Yb = Y_shuf(i1:i2, :);   % [B x T]
        % one-hot encoding: [VOCAB_SIZE x T x B]
        dlX = dlarray(onehot_encode(Xb, VOCAB_SIZE), "CTB");
        iter_sl = iter_sl + 1;
        [lossVal, grads] = dlfeval(@modelLoss, net, dlX, Yb, PAD_IDX);
        % gradient clipping: limit the L2 norm per tensor to prevent loss spikes
        for gi = 1:height(grads)
            gdata = extractdata(grads.Value{gi});
            nrm = sqrt(sum(gdata(:).^2));
            if nrm > GRAD_CLIP_NORM
                grads.Value{gi} = grads.Value{gi} * (GRAD_CLIP_NORM / nrm);
            end
        end
        epochLoss = epochLoss + extractdata(lossVal);
        % cosine LR annealing: decay from LEARN_RATE to LEARN_RATE/20 over N_EPOCHS
        lr_epoch = LEARN_RATE * (0.05 + 0.95 * 0.5 * (1 + cos(pi * (epoch-1) / N_EPOCHS)));
        [net, avgG_sl, avgSqG_sl] = adamupdate(net, grads, avgG_sl, avgSqG_sl, ...
            iter_sl, lr_epoch);
    end
    trainLossLog(epoch) = epochLoss / numBatches;
    % validation loss (no gradient)
    dlXv = dlarray(onehot_encode(X_val, VOCAB_SIZE), "CTB");
    valLossLog(epoch) = extractdata(dlfeval(@modelLoss, net, dlXv, Y_val, PAD_IDX));
    if mod(epoch, 10) == 0 || epoch == 1
        logInfo("Epoch %3d/%d  train=%.4f  val=%.4f", ... %[output:4a7f9df5]
            epoch, N_EPOCHS, trainLossLog(epoch), valLossLog(epoch)); %[output:4a7f9df5]
    end
end %[output:group:212cbc0f]
figure("Name", "R05 Training curves"); %[output:9d144296]
plot(1:N_EPOCHS, trainLossLog, "b-", LineWidth=1.5, DisplayName="Train"); %[output:9d144296]
hold on; %[output:9d144296]
plot(1:N_EPOCHS, valLossLog,   "r--", LineWidth=1.5, DisplayName="Validation"); %[output:9d144296]
xlabel("Epoch"); ylabel("Cross-entropy loss"); %[output:9d144296]
title("Character-level LSTM: the val-loss plateau is the main evidence of the data-scale limit"); %[output:9d144296]
legend; grid on; %[output:9d144296]
%[text] **Note:** the plateau (the val loss stops improving at about epoch 30-50) is the main teaching point. The validity numbers (Markov ~9%, LSTM ~5%) differ by only ~4 pp at N=300 samples, a borderline difference (z about 1.6-2.0 and p about 0.04-0.10, changing from run to run; the 95% CIs overlap or just touch). Do not over-interpret the raw validity gap. Judge by the loss curve.
logInfo("Training complete. Final train/val: %.4f / %.4f", ... %[output:group:31c79f25] %[output:39e50982]
    trainLossLog(end), valLossLog(end)); %[output:group:31c79f25] %[output:39e50982]
%%
%[text] ## Section 8: SMILES generation with temperature sampling
logSection("R05", "Section 8: SMILES Generation by Temperature Sampling", "Research L4"); %[output:51f7354f]
%[text] **Concept:** autoregressive decoding. After training, a new SMILES is generated one character at a time:
%[text] 1. Input the START token and run the LSTM forward pass.
%[text] 2. Sample the next character from the output distribution.
%[text] 3. Use the sampled character as the next input.
%[text] 4. Repeat until the END token is sampled or MAX\_SEQ\_LEN is reached. \
%[text] The temperature T adjusts the balance of exploration vs exploitation: `P_T(c) = softmax( log P(c) / T )`
%[text] - T \< 1: a sharper distribution -- conservative, fewer invalid characters
%[text] - T \> 1: a flatter distribution -- creative but more invalid SMILES \
%[text] **Note:** at each generation step the growing prefix is fed to the LSTM (not just the last token). This is O(T^2) but correct. A stateful LSTM with HasStateInputs=true is O(T).
%[text] **Grammar constraints (extended):** generateSmiles() applies 5 masking rules:
%[text] - (1) Start-position mask: only atom characters and `[` can be the first token.
%[text] - (2) Parenthesis/bracket depth: `)` is forbidden when paren_depth=0. The same for `[`.
%[text] - (3) Mask inside brackets: `(` and `[` are forbidden inside a `[ ]` atom.
%[text] - (4) END is forbidden while a parenthesis or bracket is unclosed (t < maxLen-3).
%[text] - (5) Forced closure: at maxLen-3, open delimiters are forced to close before END. \
%[text] These rules remove the most common invalid patterns. Structural problems (aromatic valence) need a larger training corpus.
logInfo("Generating %d SMILES (T=%.2f) ...", N_GENERATED, TEMPERATURE); %[output:8aac22d1]
generatedSmiles = strings(N_GENERATED, 1);
for g = 1:N_GENERATED %[output:group:6d303c98]
    generatedSmiles(g) = generateSmiles(net, START_IDX, END_IDX, PAD_IDX, ...
        VOCAB_SIZE, MAX_SEQ_LEN, TEMPERATURE, idx2char, char2idx);
    logProgress(g, N_GENERATED, "Generating (before RL)"); %[output:535ee887]
end %[output:group:6d303c98]
logInfo("Sample of generated SMILES (first 8):"); %[output:1ff661bd]
for k = 1:min(8, N_GENERATED) %[output:group:80665e92]
    logInfo("  [%3d] %s", k, generatedSmiles(k)); %[output:083d873b]
end %[output:group:80665e92]
%%
%[text] ## Section 9: Analysis of validity, diversity, novelty and properties
logSection("R05", "Section 9: Validity, Uniqueness, Novelty, and Property Analysis", "Research L4"); %[output:792c1272]
%[text] **CONCEPT:** Four Canonical Metrics for Generative Models (Brown et al. 2019)
%[text] **Validity:** fraction of generated SMILES that RDKit can parse. Reflects how well the model has learned SMILES grammar.
%[text] **Uniqueness:** fraction of VALID generated SMILES that are distinct. Low uniqueness = model is collapsing to a few structures.
%[text] **Novelty:** fraction of UNIQUE valid SMILES not in the training set. Low novelty = model is memorising, not generalising.
%[text] **Property KL:** KL divergence between generated and training property distributions.  Low KL = model reproduces the "style" of the training corpus.  High KL = distributional shift.
%[text] **NOTE:** With 500 training molecules and ~80K parameters (HIDDEN=128):
%[text] - Validity ~ 5-20% with grammar-constrained sampling (paren/bracket masking); ~ 0-2% without constraints (see the Section 5 concept note)
%[text] - Uniqueness ~ 60-90% (some repetition)
%[text] - Novelty ~ 40-70% (some novel combinations) \
%[text] Low validity is expected -- it demonstrates the scaling challenge. Production models (REINVENT, MolGPT) achieve \>95% using 10^6+ molecules.
validGenMask = false(N_GENERATED, 1);
for k = 1:N_GENERATED %[output:group:32e7e535]
    try
        validGenMask(k) = emk.mol.isValid(generatedSmiles(k));
    catch
        validGenMask(k) = false;
    end
    logProgress(k, N_GENERATED, "Validating (generated)"); %[output:7809c526]
end %[output:group:32e7e535]
validGenSmiles = generatedSmiles(validGenMask);
nValid   = sum(validGenMask);
nUnique  = numel(unique(validGenSmiles));
nNovel   = sum(~ismember(validGenSmiles, smilesOriginal));  % novelty vs canonical training set
logInfo("Generation before RL -- total %d", N_GENERATED); %[output:0156bee2]
logInfo("  Validity:    %d/%d  (%.1f%%)", nValid,  N_GENERATED, 100*nValid/N_GENERATED); %[output:27ca4e29]
logInfo("  Diversity:  %d/%d  (%.1f%%)", nUnique, max(nValid,1), 100*nUnique/max(nValid,1)); %[output:3d30bebc]
logInfo("  Novelty:     %d/%d  (%.1f%%)", nNovel,  max(nValid,1), 100*nNovel/max(nValid,1)); %[output:8f50052e]
%[text] Property distribution: generated vs training
FEAT_NAMES = ["MolWt", "LogP"];
propsGen   = batchDescriptors(validGenSmiles(1:min(50,nValid)), FEAT_NAMES);
propsTrain = batchDescriptors(smilesOriginal, FEAT_NAMES);  % property dist of original molecules
if ~isempty(propsGen) && ~isempty(propsTrain) %[output:group:034164e0]
    figure("Name", "R05 Property Distribution (pre-RL)"); %[output:8f999b23]
    titles = ["Molecular Weight", "LogP (Lipophilicity)"];
    units  = ["Da", "log units"];
    for fi = 1:numel(FEAT_NAMES)
        subplot(1, 2, fi); hold on; %[output:8f999b23]
        histogram(propsTrain(:,fi), 20, Normalization="probability", ...
            FaceColor=[0.2 0.6 0.8], DisplayName="Training");
        histogram(propsGen(:,fi),   20, Normalization="probability", ...
            FaceColor=[0.9 0.4 0.2], FaceAlpha=0.7, DisplayName="Generated");
        xlabel(sprintf("%s (%s)", FEAT_NAMES(fi), units(fi)));
        ylabel("Probability density");
        title(titles(fi)); legend; grid on;
    end
    sgtitle("Generated vs training: property distributions (before RL)"); %[output:8f999b23]
end %[output:group:034164e0]
%%
%[text] ## Section 10: Save the checkpoint and summary
logSection("R05", "Section 10: Save Checkpoint and Summary", "Research L4"); %[output:29e40255]
%[text] **Concept:** serializing the trained model. By saving the trained network and vocabulary: (a) generation can be resumed in a new session without retraining; (b) it can be passed to R06 r06\_reinforce.m for REINFORCE fine-tuning. It is saved to result/r05\_checkpoint.mat -- a fixed path that is easy to find. (result/ is in .gitignore. The file is not committed to the repository.)
%[text] Save trained model and vocabulary for use by R06
CHECKPOINT = "result/r05_checkpoint.mat";
if ~isfolder("result"); mkdir("result"); end
save(CHECKPOINT, ...
    "net", "char2idx", "idx2char", "VOCAB_SIZE", "MAX_SEQ_LEN", ...
    "START_IDX", "END_IDX", "PAD_IDX", "HIDDEN_SIZE", "TEMPERATURE", ...
    "smilesAll", "smilesProc", "X_train", "Y_train", "X_val", "Y_val");
logInfo("Checkpoint saved -> %s", CHECKPOINT); %[output:8b43e306]
logInfo("  Load it in R06: load(""result/r05_checkpoint.mat"")"); %[output:42b3a17f]
%[text] --- Summary -------------------------------------------------------
logInfo("=== R05 summary ==="); %[output:68f54059]
logInfo("Corpus:         %d valid FDA drug SMILES molecules (trained on %d molecules after augmentation)", N_MOLS_ORIG, N_MOLS); %[output:6690e9a4]
logInfo("Vocabulary:     %d characters  |  maximum sequence length: %d", VOCAB_SIZE, MAX_T); %[output:93057c3d]
logInfo("Loss plateau:   val=%.4f (epoch %d+)  --  random baseline=%.4f  (perplexity=%.1f)", ... %[output:group:16520302] %[output:26ee11b6]
    min(valLossLog), find(valLossLog == min(valLossLog), 1), ... %[output:26ee11b6]
    log(VOCAB_SIZE), exp(min(valLossLog))); %[output:group:16520302] %[output:26ee11b6]
logInfo("--- Generation metrics (N=%d each; binomial SE~%.1f%%)", N_GENERATED, ... %[output:group:45d18c67] %[output:47048257]
    100*sqrt(0.10*0.90/N_GENERATED)); %[output:group:45d18c67] %[output:47048257]
if exist("nMValid", "var") %[output:group:8b4595fd]
    logInfo("Markov model:   validity=%.1f%%  diversity=%.1f%%  novelty=%.1f%%", ... %[output:9070212c]
        100*nMValid/N_MARKOV, 100*nMUnique/max(nMValid,1), 100*nMNovel/max(nMValid,1)); %[output:9070212c]
else
    logInfo("Markov model:   (run Sections 3-5 first)");
end %[output:group:8b4595fd]
logInfo("LSTM model:     validity=%.1f%%  diversity=%.1f%%  novelty=%.1f%%", ... %[output:group:3da72840] %[output:3715741f]
    100*nValid/N_GENERATED, 100*nUnique/max(nValid,1), 100*nNovel/max(nValid,1)); %[output:group:3da72840] %[output:3715741f]
logInfo("Warning: at N=%d the validity gap is not statistically significant (p~0.10)", N_GENERATED); %[output:1d890dba]
logInfo("  --> The loss plateau is the reliable evidence. The validity numbers are only a reference."); %[output:96fe50b1]
logInfo("Architecture:   LSTM(%d) -> Dropout(%.2f) -> FC(%d) -> Softmax", ... %[output:group:024924cc] %[output:31f7bc85]
    HIDDEN_SIZE, DROPOUT_RATE, VOCAB_SIZE); %[output:group:024924cc] %[output:31f7bc85]
logInfo("Parameters:     %d  (overparameterized for %d training tokens)", ... %[output:group:4892466c] %[output:3bbd9097]
    nParams, n_train * round(mean(seqLengths))); %[output:group:4892466c] %[output:3bbd9097]
logInfo("---"); %[output:28592cb2]
logInfo("Key lessons:"); %[output:80fdc894]
logInfo("  1. Main evidence: the val loss plateaus early -- an LSTM cannot learn the SMILES grammar from a few hundred molecules"); %[output:5a709bc2]
logInfo("     (a data-scale bottleneck, not the number of epochs. Not a bug in the code)"); %[output:901ddd11]
logInfo("  2. The validity gap (Markov vs LSTM) is a reference but is not statistically significant at N=300"); %[output:5b92ca0c]
logInfo("     Judge by the loss curve, not by the validity numbers"); %[output:5c5a0fd2]
logInfo("  3. Inductive bias (Markov: local transitions) outweighs expressiveness at a small N"); %[output:9f4216e5]
logInfo("  4. Production models (REINVENT, MolGPT) use 10^6-10^7 molecules"); %[output:3e3ce744]
logInfo("  5. Next step -> R06: explore reward-driven improvement with REINFORCE fine-tuning"); %[output:3ec8fa61]
%[text] ======================================================================== LOCAL FUNCTIONS
%[text] ========================================================================
function smiles = generateSmilesMarkov(transProb, startIdx, endIdx, padIdx, ...
    vocabSize, maxLen, temperature, idx2char, char2idx)
%[text] BIGRAM MARKOV CHAIN SMILES generation with grammar constraints.
%[text] **transProb:** \[vocabSize x vocabSize\] row-normalised transition probability matrix. Each row transProb(i, :) is the distribution over the next token given that the current token is i.
%[text] All 6 grammar constraint rules are identical to generateSmiles() --
%[text] only the next-token distribution differs (table lookup vs LSTM forward pass).
tokens     = startIdx;
currentTok = startIdx;
%[text] Pre-lookup grammar-critical indices (0 = absent in vocab).
parenOpenIdx    = 0;  parenCloseIdx   = 0;
bracketOpenIdx  = 0;  bracketCloseIdx = 0;
if isKey(char2idx, '(');  parenOpenIdx    = char2idx('(');  end
if isKey(char2idx, ')');  parenCloseIdx   = char2idx(')');  end
if isKey(char2idx, '[');  bracketOpenIdx  = char2idx('[');  end
if isKey(char2idx, ']');  bracketCloseIdx = char2idx(']');  end
digitIdx = zeros(1, 9);
for dk = 1:9
    dc = char('0' + dk);
    if isKey(char2idx, dc); digitIdx(dk) = char2idx(dc); end
end
VALID_FIRST = {'B','C','N','O','P','S','F','I','L','R','[','H'};
firstCharMask = zeros(vocabSize, 1);
for fk = 1:numel(VALID_FIRST)
    if isKey(char2idx, VALID_FIRST{fk})
        firstCharMask(char2idx(VALID_FIRST{fk})) = 1;
    end
end
aromPairs = {'c','C'; 'n','N'; 'o','O'; 's','S'; 'p','P'; 'b','B'};
aromaticIdxArr  = zeros(1, size(aromPairs, 1));
aliphaticIdxArr = zeros(1, size(aromPairs, 1));
nAromPairs = 0;
for ak = 1:size(aromPairs, 1)
    if isKey(char2idx, aromPairs{ak,1}) && isKey(char2idx, aromPairs{ak,2})
        nAromPairs = nAromPairs + 1;
        aromaticIdxArr(nAromPairs)  = char2idx(aromPairs{ak,1});
        aliphaticIdxArr(nAromPairs) = char2idx(aromPairs{ak,2});
    end
end
aromaticIdxArr  = aromaticIdxArr(1:nAromPairs);
aliphaticIdxArr = aliphaticIdxArr(1:nAromPairs);
%[text] Aromatic wildcard 'a' cannot be generated correctly without ring-aromaticity context tracking.  Pre-compute its index so it can be suppressed each step.
aWildcardIdx = 0;
if isKey(char2idx, 'a'); aWildcardIdx = char2idx('a'); end
%[text] Maximum simultaneous open ring bonds.  Drug SMILES rarely exceed 3; without this limit the Markov model accumulates 5-6 open ring bonds that cannot all close before maxLen, producing 0% validity.
MAX_OPEN_RINGS = 3;
%[text] Additional context-sensitive token indices (Rules 2d-2h)
cAtomIdx    = 0; if isKey(char2idx, 'C'); cAtomIdx    = char2idx('C'); end
bAtomIdx    = 0; if isKey(char2idx, 'B'); bAtomIdx    = char2idx('B'); end
lSuffixIdx  = 0; if isKey(char2idx, 'l'); lSuffixIdx  = char2idx('l'); end
rSuffixIdx  = 0; if isKey(char2idx, 'r'); rSuffixIdx  = char2idx('r'); end
stereoAtIdx = 0; if isKey(char2idx, '@'); stereoAtIdx = char2idx('@'); end
dotIdx      = 0; if isKey(char2idx, '.'); dotIdx      = char2idx('.'); end
fwdSlashIdx = 0; if isKey(char2idx, '/'); fwdSlashIdx = char2idx('/'); end
bkSlashIdx  = 0; if isKey(char2idx, char(92)); bkSlashIdx  = char2idx(char(92)); end
plusOutIdx  = 0; if isKey(char2idx, '+'); plusOutIdx  = char2idx('+'); end
eqBondIdx   = 0; if isKey(char2idx, '='); eqBondIdx   = char2idx('='); end
trplBondIdx = 0; if isKey(char2idx, '#'); trplBondIdx = char2idx('#'); end
paren_depth    = 0;
bracket_depth  = 0;
inside_bracket = false;
ring_open      = false(1, 9);
for t = 1:maxLen - 1
    % Bigram table lookup: distribution over next token given current token.
    prob_t = double(transProb(currentTok, :)');   % [vocabSize x 1]
    % Temperature scaling (same formula as generateSmiles)
    prob_t = max(prob_t, 1e-9);
    logit  = log(prob_t) / temperature;
    logit  = logit - max(logit);
    prob_t = exp(logit);
    prob_t = prob_t / sum(prob_t);
    % ---- Grammar constraints (same 6 rules as generateSmiles) -----------
    % 1. First position: restrict to valid SMILES-start characters
    if t == 1
        prob_t = prob_t .* firstCharMask;
    end
    % 2. Closing tokens forbidden when no matching opener exists
    if parenCloseIdx   > 0 && paren_depth   == 0; prob_t(parenCloseIdx)   = 0; end
    if bracketCloseIdx > 0 && bracket_depth == 0; prob_t(bracketCloseIdx) = 0; end
    % 2b. Prevent empty delimiters () and []
    if numel(tokens) > 1
        lastTok = tokens(end);
        if parenCloseIdx   > 0 && parenOpenIdx   > 0 && lastTok == parenOpenIdx
            prob_t(parenCloseIdx)   = 0;
        end
        if bracketCloseIdx > 0 && bracketOpenIdx > 0 && lastTok == bracketOpenIdx
            prob_t(bracketCloseIdx) = 0;
        end
    end
    % 2c. Ring bond depth guard: block NEW ring-opening digits when too many
    %     ring bonds are already open.  Drug SMILES rarely need more than 3
    %     simultaneous ring bonds; without this guard the Markov model
    %     accumulates open ring bonds that cannot close before maxLen.
    if sum(ring_open) >= MAX_OPEN_RINGS
        for dk_guard = 1:9
            if digitIdx(dk_guard) > 0 && ~ring_open(dk_guard)
                prob_t(digitIdx(dk_guard)) = 0;  % block only NEW opens
            end
        end
    end
    % 2d. Multi-char halogen suffix: 'l' (2nd char of Cl) valid ONLY after 'C';
    %     'r' (2nd char of Br) valid ONLY after 'B'.  All other placements create
    %     unrecognised atom symbols that RDKit rejects immediately.
    prevTok = tokens(end);
    if lSuffixIdx > 0 && prevTok ~= cAtomIdx; prob_t(lSuffixIdx) = 0; end
    if rSuffixIdx > 0 && prevTok ~= bAtomIdx; prob_t(rSuffixIdx) = 0; end
    % 2e. '@' (stereochemistry) is valid ONLY inside '[ ]' atom blocks.
    if ~inside_bracket && stereoAtIdx > 0; prob_t(stereoAtIdx) = 0; end
    % 2f. '.' creates disconnected fragments; target is single connected molecules.
    if dotIdx > 0; prob_t(dotIdx) = 0; end
    % 2g. '/' and '\' (E/Z bond direction) require adjacent '=' context; block both.
    if fwdSlashIdx > 0; prob_t(fwdSlashIdx) = 0; end
    if bkSlashIdx  > 0; prob_t(bkSlashIdx)  = 0; end
    % 2h. '+' (charge) outside '[ ]' is a SMILES syntax error.
    if ~inside_bracket && plusOutIdx > 0; prob_t(plusOutIdx) = 0; end
    % 3. Inside bracket: '(' and '[' are not valid (brackets do not nest).
    %    CRITICAL: block ring closure digits inside brackets.  Without this,
    %    the model generates '[N1]'-style invalid bracket atoms AND the
    %    ring_open state tracker toggles incorrectly, causing systematic
    %    ring mismatch that makes every subsequent ring closure invalid.
    %    Also block bond descriptors '=' and '#' (not part of bracket atom syntax).
    if inside_bracket
        if parenOpenIdx   > 0; prob_t(parenOpenIdx)   = 0; end
        if bracketOpenIdx > 0; prob_t(bracketOpenIdx) = 0; end
        for dk3 = 1:9
            if digitIdx(dk3) > 0; prob_t(digitIdx(dk3)) = 0; end
        end
        if eqBondIdx   > 0; prob_t(eqBondIdx)   = 0; end
        if trplBondIdx > 0; prob_t(trplBondIdx) = 0; end
    end
    % 4. Block END while any delimiter or ring bond is unclosed.
    if bracket_depth > 0 || paren_depth > 0 || any(ring_open)
        prob_t(endIdx) = 0;
    end
    % 5. Force-close open delimiters / ring bonds when insufficient steps remain.
    %    nOpenTokens = number of closing tokens still needed (1 per open bracket/paren/ring).
    %    If remaining steps <= nOpenTokens, start force-closing immediately.
    %    Replaces hardcoded maxLen-3 budget which fails when multiple rings are open.
    nOpenTokens = bracket_depth + paren_depth + sum(ring_open);
    if (maxLen - 1 - t) <= nOpenTokens
        if bracket_depth > 0 && bracketCloseIdx > 0
            prob_t(:) = 0;  prob_t(bracketCloseIdx) = 1;
        elseif paren_depth > 0 && parenCloseIdx > 0
            prob_t(:) = 0;  prob_t(parenCloseIdx) = 1;
        elseif any(ring_open)
            open_d = find(ring_open, 1);
            if digitIdx(open_d) > 0
                prob_t(:) = 0;  prob_t(digitIdx(open_d)) = 1;
            end
        end
    end
    % 6. Redirect aromatic atom probability to aliphatic equivalents.
    %    Also block aromatic wildcard 'a': valid only in SMARTS / specific
    %    ring-aromatic contexts that the Markov model cannot track.
    for ak = 1:nAromPairs
        prob_t(aliphaticIdxArr(ak)) = prob_t(aliphaticIdxArr(ak)) + prob_t(aromaticIdxArr(ak));
        prob_t(aromaticIdxArr(ak))  = 0;
    end
    if aWildcardIdx > 0; prob_t(aWildcardIdx) = 0; end
    % Renormalise; fallback to uniform over non-special tokens if all masked.
    % NOTE: re-apply END block AFTER fallback -- the fallback resets prob_t(:)=1
    % which would undo Rule 4 and allow END to be sampled inside open brackets/parens.
    s = sum(prob_t);
    if s <= 0
        prob_t(:) = 1;
        prob_t(padIdx)   = 0;
        prob_t(startIdx) = 0;
        % Re-apply END block so fallback cannot override grammar constraint
        if bracket_depth > 0 || paren_depth > 0 || any(ring_open)
            prob_t(endIdx) = 0;
        end
        s = sum(prob_t);
        if s > 0; prob_t = prob_t / s; end
    else
        prob_t = prob_t / s;
    end
    nextIdx = randsample(vocabSize, 1, true, prob_t);
    tokens(end+1) = nextIdx; %#ok<AGROW>
    currentTok = nextIdx;
    % Update grammar state
    if     parenOpenIdx    > 0 && nextIdx == parenOpenIdx
        paren_depth = paren_depth + 1;
    elseif parenCloseIdx   > 0 && nextIdx == parenCloseIdx
        paren_depth = paren_depth - 1;
    elseif bracketOpenIdx  > 0 && nextIdx == bracketOpenIdx
        bracket_depth  = bracket_depth + 1;
        inside_bracket = true;
    elseif bracketCloseIdx > 0 && nextIdx == bracketCloseIdx
        bracket_depth  = bracket_depth - 1;
        inside_bracket = (bracket_depth > 0);
    end
    % Ring closure state: toggle ONLY outside brackets.
    % Inside brackets, digits are part of isotope/H-count notation, NOT ring closures.
    % Toggling inside brackets would corrupt ring_open and cause every subsequent
    % ring closure to fail -- the dominant cause of 0% Markov validity.
    if ~inside_bracket
        for dk = 1:9
            if digitIdx(dk) > 0 && nextIdx == digitIdx(dk)
                ring_open(dk) = ~ring_open(dk); break;
            end
        end
    end
    if nextIdx == endIdx; break; end
end
%[text] **Decode:** skip START; stop at END/PAD; restore Cl/Br placeholders.
charList = {};
for i = 2:numel(tokens)
    idx = tokens(i);
    if idx == endIdx || idx == padIdx; break; end
    if idx == startIdx; continue; end
    if isKey(idx2char, idx)
        charList{end+1} = idx2char(idx); %#ok<AGROW>
    end
end
smiles = string(strjoin(charList, ""));
smiles = strrep(strrep(smiles, "L", "Cl"), "R", "Br");
end
function Xoh = onehot_encode(seqMat, vocabSize)
%[text] ONE-HOT ENCODE a \[N x T\] integer matrix to single \[vocabSize x T x N\].
%[text] Vectorised via linear indexing: no nested loops, scales to large N.
[N, T] = size(seqMat);
Xoh = zeros(vocabSize, T, N, "single");
valid = seqMat >= 1 & seqMat <= vocabSize;   % [N x T] logical mask
[nz_n, nz_t] = find(valid);                  % row (N) and col (T) of valid entries
nz_c = double(seqMat(valid));                % character indices (column-major order)
%[text] Linear index into \[vocabSize x T x N\]: Xoh(c, t, n)
linIdx = nz_c + (nz_t - 1) * vocabSize + (nz_n - 1) * vocabSize * T;
Xoh(linIdx) = 1;
end
function [loss, grads] = modelLoss(net, dlX, Ytarget, padIdx)
%[text] MASKED CROSS-ENTROPY LOSS for sequence-to-sequence training.
%[text] **dlX:** dlarray \[VOCAB\_SIZE x T x B\] 'CTB'
%[text] **Ytarget:** single  \[B x T\]  integer target token indices
%[text] **padIdx:** scalar  PAD token index to mask
pred   = forward(net, dlX);          % [V x T x B] 'CTB'
V      = size(pred, 1);
T      = size(pred, 2);
B      = size(pred, 3);
predR  = reshape(stripdims(pred), V, T*B);   % [V x T*B]
%[text] **Target:** \[B x T\] -\> \[T x B\] column-major -\> \[1 x T\*B\]
Yt = single(reshape(permute(Ytarget, [2 1]), 1, T*B));
%[text] One-hot target matrix \[V x T\*B\] -- vectorised via linear indexing (same as onehot\_encode).
%[text] Avoids T\*B loop iterations (~3000 per batch) that dominated modelLoss runtime.
targetOH  = zeros(V, T*B, "single");
valid_t   = Yt >= 1 & Yt <= V;              % [1 x T*B] logical mask
validCols = find(valid_t);                   % column indices of valid tokens
validRows = double(Yt(valid_t));             % row indices (character indices)
if ~isempty(validCols)
    linIdx_t = validRows(:) + (double(validCols(:)) - 1) * V;
    targetOH(linIdx_t) = 1;
end
dlTarget = dlarray(targetOH);
%[text] **Mask:** 1 where target != PAD
mask    = dlarray(single(Yt ~= padIdx));   % [1 x T*B]
nTokens = max(sum(extractdata(mask)), 1);
%[text] **Cross entropy:** -sum\_v target\_OH(v,i) \* log(pred(v,i)), summed per pos
logPred = log(predR + 1e-8);                       % [V x T*B]
ce      = -sum(dlTarget .* logPred, 1);            % [1 x T*B]
loss    = sum(ce .* mask) / nTokens;               % scalar
grads = dlgradient(loss, net.Learnables);
end
function smiles = generateSmiles(net, startIdx, endIdx, padIdx, ...
    vocabSize, maxLen, temperature, idx2char, char2idx)
%[text] AUTOREGRESSIVE SMILES GENERATION with temperature sampling and extended grammar constraints.  Feeds growing prefix to LSTM; O(T^2) but correct.
%[text] Grammar constraints (6 rules -- see Section 5 concept note for details): 1. First-position mask  2. Paren/bracket depth  3. Ring-depth guard 4. Inside-bracket mask  5. END blocked while delimiters open 6. Force-close near maxLen
tokens = startIdx;
%[text] Pre-lookup grammar-critical token indices (0 = absent in vocabulary).
parenOpenIdx    = 0;  parenCloseIdx   = 0;
bracketOpenIdx  = 0;  bracketCloseIdx = 0;
if isKey(char2idx, '(');  parenOpenIdx    = char2idx('(');  end
if isKey(char2idx, ')');  parenCloseIdx   = char2idx(')');  end
if isKey(char2idx, '[');  bracketOpenIdx  = char2idx('[');  end
if isKey(char2idx, ']');  bracketCloseIdx = char2idx(']');  end
%[text] Pre-lookup ring closure digit indices (digits '1'-'9').
digitIdx = zeros(1, 9);  % digitIdx(d) = vocab index for char d (1=>'1', ..., 9=>'9')
for dk = 1:9
    dc = char('0' + dk);
    if isKey(char2idx, dc); digitIdx(dk) = char2idx(dc); end
end
%[text] Valid SMILES-start character mask: aliphatic atom letters + '\['.
%[text] Aromatic atoms excluded: Rule 6 redirects them to aliphatic equivalents, so they must also be excluded from valid first-position characters.
%[text] Digits, '/', '\\', '=', '\#', '.', '(', ')', '@', '+', '-' are illegal starts.
VALID_FIRST = {'B','C','N','O','P','S','F','I','L','R','[','H'};
firstCharMask = zeros(vocabSize, 1);
for fk = 1:numel(VALID_FIRST)
    if isKey(char2idx, VALID_FIRST{fk})
        firstCharMask(char2idx(VALID_FIRST{fk})) = 1;
    end
end
%[text] Pre-compute aromatic -\> aliphatic index redirects (Rule 6).
%[text] Aromatic atoms (c, n, o, s, p, b) are only valid inside aromatic ring closures.
%[text] Tracking aromatic ring context is complex; instead we redirect their probability mass to the aliphatic equivalent at generation time.  This keeps ring-notation
%[text] SMILES generatable (C1CCCCC1 for cyclohexane) while avoiding illegal 'c' outside rings.
aromPairs = {'c','C'; 'n','N'; 'o','O'; 's','S'; 'p','P'; 'b','B'};
aromaticIdxArr  = zeros(1, size(aromPairs, 1));
aliphaticIdxArr = zeros(1, size(aromPairs, 1));
nAromPairs = 0;
for ak = 1:size(aromPairs, 1)
    if isKey(char2idx, aromPairs{ak,1}) && isKey(char2idx, aromPairs{ak,2})
        nAromPairs = nAromPairs + 1;
        aromaticIdxArr(nAromPairs)  = char2idx(aromPairs{ak,1});
        aliphaticIdxArr(nAromPairs) = char2idx(aromPairs{ak,2});
    end
end
aromaticIdxArr  = aromaticIdxArr(1:nAromPairs);
aliphaticIdxArr = aliphaticIdxArr(1:nAromPairs);
%[text] Aromatic wildcard 'a' -- suppress in generation (same reason as Markov).
aWildcardIdx = 0;
if isKey(char2idx, 'a'); aWildcardIdx = char2idx('a'); end
%[text] Maximum simultaneous open ring bonds (same constant as generateSmilesMarkov).
MAX_OPEN_RINGS = 3;
%[text] Additional context-sensitive token indices (Rules 2d-2h, same as Markov)
cAtomIdx    = 0; if isKey(char2idx, 'C'); cAtomIdx    = char2idx('C'); end
bAtomIdx    = 0; if isKey(char2idx, 'B'); bAtomIdx    = char2idx('B'); end
lSuffixIdx  = 0; if isKey(char2idx, 'l'); lSuffixIdx  = char2idx('l'); end
rSuffixIdx  = 0; if isKey(char2idx, 'r'); rSuffixIdx  = char2idx('r'); end
stereoAtIdx = 0; if isKey(char2idx, '@'); stereoAtIdx = char2idx('@'); end
dotIdx      = 0; if isKey(char2idx, '.'); dotIdx      = char2idx('.'); end
fwdSlashIdx = 0; if isKey(char2idx, '/'); fwdSlashIdx = char2idx('/'); end
bkSlashIdx  = 0; if isKey(char2idx, char(92)); bkSlashIdx  = char2idx(char(92)); end
plusOutIdx  = 0; if isKey(char2idx, '+'); plusOutIdx  = char2idx('+'); end
eqBondIdx   = 0; if isKey(char2idx, '='); eqBondIdx   = char2idx('='); end
trplBondIdx = 0; if isKey(char2idx, '#'); trplBondIdx = char2idx('#'); end
%[text] Grammar state
paren_depth    = 0;      % unclosed '(' count
bracket_depth  = 0;      % unclosed '[' count (0 or 1 in valid SMILES)
inside_bracket = false;  % true when currently inside a '[ ]' atom block
ring_open      = false(1, 9);  % ring_open(d): true when digit d has been seen an odd
                               % number of times (ring bond opened but not yet closed)
for t = 1:maxLen - 1
    T_curr = numel(tokens);
    % Build one-hot prefix: [V x T_curr x 1]
    xenc = zeros(vocabSize, T_curr, 1, "single");
    for i = 1:T_curr
        c = tokens(i);
        if c >= 1 && c <= vocabSize
            xenc(c, i, 1) = 1;
        end
    end
    dlX  = dlarray(xenc, "CTB");
    pred = predict(net, dlX);                       % [V x T_curr x 1]
    prob = double(extractdata(pred(:, end, 1)));    % last time step: [V x 1]
    prob = max(prob, 1e-9);
    % Temperature sampling
    logit  = log(prob) / temperature;
    logit  = logit - max(logit);                    % numerical stability
    prob_t = exp(logit);
    prob_t = prob_t / sum(prob_t);
    % ---- Grammar constraints (applied in priority order) ---------------
    % 1. First-position: restrict to valid SMILES-start characters only
    if t == 1
        prob_t = prob_t .* firstCharMask;
    end
    % 2. Closing tokens forbidden when no matching opener exists
    if parenCloseIdx   > 0 && paren_depth   == 0; prob_t(parenCloseIdx)   = 0; end
    if bracketCloseIdx > 0 && bracket_depth == 0; prob_t(bracketCloseIdx) = 0; end
    % 2b. Prevent empty delimiters: ')' immediately after '(' or ']' after '['
    %     Empty branches () and empty brackets [] are never valid SMILES.
    if numel(tokens) > 1
        lastTok = tokens(end);
        if parenCloseIdx   > 0 && parenOpenIdx   > 0 && lastTok == parenOpenIdx
            prob_t(parenCloseIdx)   = 0;
        end
        if bracketCloseIdx > 0 && bracketOpenIdx > 0 && lastTok == bracketOpenIdx
            prob_t(bracketCloseIdx) = 0;
        end
    end
    % 2c. Ring bond depth guard: block NEW ring-opening digits when too many
    %     are already open.  Limits simultaneous open ring bonds to MAX_OPEN_RINGS.
    if sum(ring_open) >= MAX_OPEN_RINGS
        for dk_guard = 1:9
            if digitIdx(dk_guard) > 0 && ~ring_open(dk_guard)
                prob_t(digitIdx(dk_guard)) = 0;  % block only NEW opens
            end
        end
    end
    % 2d. Multi-char halogen suffix: 'l' valid ONLY after 'C'; 'r' ONLY after 'B'.
    prevTok = tokens(end);
    if lSuffixIdx > 0 && prevTok ~= cAtomIdx; prob_t(lSuffixIdx) = 0; end
    if rSuffixIdx > 0 && prevTok ~= bAtomIdx; prob_t(rSuffixIdx) = 0; end
    % 2e. '@' (stereochemistry) valid ONLY inside '[ ]' atom blocks.
    if ~inside_bracket && stereoAtIdx > 0; prob_t(stereoAtIdx) = 0; end
    % 2f. '.' (disconnect) blocked; target is single connected molecules.
    if dotIdx > 0; prob_t(dotIdx) = 0; end
    % 2g. '/' and '\' (E/Z bond direction) require adjacent '=' context; block both.
    if fwdSlashIdx > 0; prob_t(fwdSlashIdx) = 0; end
    if bkSlashIdx  > 0; prob_t(bkSlashIdx)  = 0; end
    % 2h. '+' (charge) outside '[ ]' is invalid SMILES syntax.
    if ~inside_bracket && plusOutIdx > 0; prob_t(plusOutIdx) = 0; end
    % 3. Inside bracket: several tokens are invalid in bracket atom content.
    %    CRITICAL: block ring closure digits inside brackets.  Without this,
    %    the model generates '[N1]'-style invalid bracket atoms AND the
    %    ring_open state tracker toggles incorrectly, causing systematic
    %    ring mismatch that makes every subsequent ring closure invalid.
    %    Also block bond descriptors '=' and '#' (not part of bracket atom syntax).
    if inside_bracket
        if parenOpenIdx   > 0; prob_t(parenOpenIdx)   = 0; end
        if bracketOpenIdx > 0; prob_t(bracketOpenIdx) = 0; end
        for dk3 = 1:9
            if digitIdx(dk3) > 0; prob_t(digitIdx(dk3)) = 0; end
        end
        if eqBondIdx   > 0; prob_t(eqBondIdx)   = 0; end
        if trplBondIdx > 0; prob_t(trplBondIdx) = 0; end
    end
    % 4. Block END while any delimiter or ring bond is unclosed.
    if bracket_depth > 0 || paren_depth > 0 || any(ring_open)
        prob_t(endIdx) = 0;
    end
    % 5. Force-close open delimiters / ring bonds when insufficient steps remain.
    %    nOpenTokens = number of closing tokens still needed (1 per open bracket/paren/ring).
    %    If remaining steps <= nOpenTokens, start force-closing immediately.
    %    Replaces hardcoded maxLen-3 budget which fails when multiple rings are open.
    nOpenTokens = bracket_depth + paren_depth + sum(ring_open);
    if (maxLen - 1 - t) <= nOpenTokens
        if bracket_depth > 0 && bracketCloseIdx > 0
            prob_t(:) = 0;  prob_t(bracketCloseIdx) = 1;
        elseif paren_depth > 0 && parenCloseIdx > 0
            prob_t(:) = 0;  prob_t(parenCloseIdx) = 1;
        elseif any(ring_open)
            open_d = find(ring_open, 1);
            if digitIdx(open_d) > 0
                prob_t(:) = 0;  prob_t(digitIdx(open_d)) = 1;
            end
        end
    end
    % 6. Redirect aromatic atom probability to aliphatic equivalents.
    %    Aromatic atoms without a closed aromatic ring produce invalid SMILES.
    %    Transferring probability mass (c->C, n->N, ...) ensures the model's
    %    learned frequency for aromatic atoms still contributes to generation,
    %    just via their aliphatic equivalents.  Ring SMILES like C1CCCCC1 remain
    %    fully generatable; only the aromatic shorthand is suppressed.
    %    Also block 'a' (aromatic wildcard) -- same reason as generateSmilesMarkov.
    for ak = 1:nAromPairs
        prob_t(aliphaticIdxArr(ak)) = prob_t(aliphaticIdxArr(ak)) + prob_t(aromaticIdxArr(ak));
        prob_t(aromaticIdxArr(ak))  = 0;
    end
    if aWildcardIdx > 0; prob_t(aWildcardIdx) = 0; end
    % Renormalise; fallback to uniform over non-special tokens if all masked.
    % NOTE: re-apply END block AFTER fallback -- the fallback resets prob_t(:)=1
    % which would undo Rule 4 and allow END to be sampled inside open brackets/parens.
    s = sum(prob_t);
    if s <= 0
        prob_t(:) = 1;
        prob_t(padIdx)   = 0;
        prob_t(startIdx) = 0;
        % Re-apply END block so fallback cannot override grammar constraint
        if bracket_depth > 0 || paren_depth > 0 || any(ring_open)
            prob_t(endIdx) = 0;
        end
        s = sum(prob_t);
        if s > 0; prob_t = prob_t / s; end
    else
        prob_t = prob_t / s;
    end
    nextIdx = randsample(vocabSize, 1, true, prob_t);
    tokens(end+1) = nextIdx; %#ok<AGROW>
    % Update grammar state counters
    if     parenOpenIdx    > 0 && nextIdx == parenOpenIdx
        paren_depth = paren_depth + 1;
    elseif parenCloseIdx   > 0 && nextIdx == parenCloseIdx
        paren_depth = paren_depth - 1;
    elseif bracketOpenIdx  > 0 && nextIdx == bracketOpenIdx
        bracket_depth  = bracket_depth + 1;
        inside_bracket = true;
    elseif bracketCloseIdx > 0 && nextIdx == bracketCloseIdx
        bracket_depth  = bracket_depth - 1;
        inside_bracket = (bracket_depth > 0);
    end
    % Update ring closure state: toggle ONLY outside brackets.
    % Inside brackets, digits are isotope/H-count notation, NOT ring closures.
    % Toggling inside brackets would corrupt ring_open and cause systematic
    % ring mismatch failure in all subsequent ring closures.
    if ~inside_bracket
        for dk = 1:9
            if digitIdx(dk) > 0 && nextIdx == digitIdx(dk)
                ring_open(dk) = ~ring_open(dk);
                break;
            end
        end
    end
    if nextIdx == endIdx; break; end
end
%[text] **Decode:** skip START token; stop at END/PAD.
%[text] Restore two-char atom placeholders: L -\> Cl,  R -\> Br.
charList = {};
for i = 2:numel(tokens)
    idx = tokens(i);
    if idx == endIdx || idx == padIdx; break; end
    if idx == startIdx; continue; end           % skip spurious embedded START tokens
    if isKey(idx2char, idx)
        charList{end+1} = idx2char(idx); %#ok<AGROW>
    end
end
smiles = string(strjoin(charList, ""));
smiles = strrep(strrep(smiles, "L", "Cl"), "R", "Br");
end
function props = batchDescriptors(smilesList, featNames)
%[text] COMPUTE DESCRIPTOR MATRIX \[N\_valid x numel(featNames)\] from SMILES list.
N     = numel(smilesList);
props = zeros(N, numel(featNames));
valid = false(N, 1);
for k = 1:N
    try
        mol = emk.mol.fromSmiles(smilesList(k));
        s   = emk.descriptor.calculate(mol, featNames);
        for fi = 1:numel(featNames)
            props(k, fi) = s.(featNames(fi));
        end
        valid(k) = true;
    catch; end
end
props = props(valid, :);
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:7579eb61]
%   data: {"dataType":"text","outputData":{"text":"[16:33:44][INFO]  --- R05 | Section 0: Setup and Configuration  [Research L4] ---\n","truncated":false}}
%---
%[output:4f38224b]
%   data: {"dataType":"text","outputData":{"text":"[16:33:53][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:2d902e3f]
%   data: {"dataType":"text","outputData":{"text":"[16:33:53][INFO]  Toolboxes: Deep Learning=1\n","truncated":false}}
%---
%[output:399c9744]
%   data: {"dataType":"text","outputData":{"text":"[16:33:53][INFO]  R05: setup complete (HIDDEN=128  EPOCHS=150  TEMP=0.80  AUG=1x)\n","truncated":false}}
%---
%[output:71cddbc4]
%   data: {"dataType":"text","outputData":{"text":"[16:33:53][INFO]  --- R05 | Section 1: Load SMILES Corpus  [Research L4] ---\n","truncated":false}}
%---
%[output:10bd883b]
%   data: {"dataType":"text","outputData":{"text":"[16:33:54][INFO]  Local fda_drugs.csv:          200 rows\n","truncated":false}}
%---
%[output:3589f364]
%   data: {"dataType":"text","outputData":{"text":"[16:33:54][INFO]  Corpus 201-500: using only FDA drugs + ChEMBL approved drugs\n","truncated":false}}
%---
%[output:8bd1de8b]
%   data: {"dataType":"text","outputData":{"text":"[16:33:54][INFO]    (everyday\/forensic excluded -- mixing domains degrades the model at a small N)\n","truncated":false}}
%---
%[output:037be977]
%   data: {"dataType":"text","outputData":{"text":"[16:33:54][INFO]  Local corpus: 200 SMILES (before the ChEMBL fetch)\n","truncated":false}}
%---
%[output:80ad379b]
%   data: {"dataType":"text","outputData":{"text":"[16:33:54][INFO]  ChEMBL cache hit: loaded 450 \/ 865 rows\n","truncated":false}}
%---
%[output:187dbf08]
%   data: {"dataType":"text","outputData":{"text":"[16:33:54][INFO]  After deduplication: 649 unique SMILES\n","truncated":false}}
%---
%[output:82d0af4a]
%   data: {"dataType":"text","outputData":{"text":"[16:33:54][INFO]  Training corpus: 500 (target=500)\n","truncated":false}}
%---
%[output:95c57484]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   0% (  1\/500) Validating SMILES\r[----------]   0% (  2\/500) Validating SMILES\r[----------]   1% (  3\/500) Validating SMILES\r[----------]   1% (  4\/500) Validating SMILES\r[----------]   1% (  5\/500) Validating SMILES\r[----------]   1% (  6\/500) Validating SMILES\r[----------]   1% (  7\/500) Validating SMILES\r[----------]   2% (  8\/500) Validating SMILES\r[----------]   2% (  9\/500) Validating SMILES\r[----------]   2% ( 10\/500) Validating SMILES\r[----------]   2% ( 11\/500) Validating SMILES\r[----------]   2% ( 12\/500) Validating SMILES\r[----------]   3% ( 13\/500) Validating SMILES\r[----------]   3% ( 14\/500) Validating SMILES\r[----------]   3% ( 15\/500) Validating SMILES\r[----------]   3% ( 16\/500) Validating SMILES\r[----------]   3% ( 17\/500) Validating SMILES\r[----------]   4% ( 18\/500) Validating SMILES\r[----------]   4% ( 19\/500) Validating SMILES\r[----------]   4% ( 20\/500) Validating SMILES\r[----------]   4% ( 21\/500) Validating SMILES\r[----------]   4% ( 22\/500) Validating SMILES\r[----------]   5% ( 23\/500) Validating SMILES\r[----------]   5% ( 24\/500) Validating SMILES\r[#---------]   5% ( 25\/500) Validating SMILES\r[#---------]   5% ( 26\/500) Validating SMILES\r[#---------]   5% ( 27\/500) Validating SMILES\r[#---------]   6% ( 28\/500) Validating SMILES\r[#---------]   6% ( 29\/500) Validating SMILES\r[#---------]   6% ( 30\/500) Validating SMILES\r[#---------]   6% ( 31\/500) Validating SMILES\r[#---------]   6% ( 32\/500) Validating SMILES\r[#---------]   7% ( 33\/500) Validating SMILES\r[#---------]   7% ( 34\/500) Validating SMILES\r[#---------]   7% ( 35\/500) Validating SMILES\r[#---------]   7% ( 36\/500) Validating SMILES\r[#---------]   7% ( 37\/500) Validating SMILES\r[#---------]   8% ( 38\/500) Validating SMILES\r[#---------]   8% ( 39\/500) Validating SMILES\r[#---------]   8% ( 40\/500) Validating SMILES\r[#---------]   8% ( 41\/500) Validating SMILES\r[#---------]   8% ( 42\/500) Validating SMILES\r[#---------]   9% ( 43\/500) Validating SMILES\r[#---------]   9% ( 44\/500) Validating SMILES\r[#---------]   9% ( 45\/500) Validating SMILES\r[#---------]   9% ( 46\/500) Validating SMILES\r[#---------]   9% ( 47\/500) Validating SMILES\r[#---------]  10% ( 48\/500) Validating SMILES\r[#---------]  10% ( 49\/500) Validating SMILES\r[#---------]  10% ( 50\/500) Validating SMILES\r[#---------]  10% ( 51\/500) Validating SMILES\r[#---------]  10% ( 52\/500) Validating SMILES\r[#---------]  11% ( 53\/500) Validating SMILES\r[#---------]  11% ( 54\/500) Validating SMILES\r[#---------]  11% ( 55\/500) Validating SMILES\r[#---------]  11% ( 56\/500) Validating SMILES\r[#---------]  11% ( 57\/500) Validating SMILES\r[#---------]  12% ( 58\/500) Validating SMILES\r[#---------]  12% ( 59\/500) Validating SMILES\r[#---------]  12% ( 60\/500) Validating SMILES\r[#---------]  12% ( 61\/500) Validating SMILES\r[#---------]  12% ( 62\/500) Validating SMILES\r[#---------]  13% ( 63\/500) Validating SMILES\r[#---------]  13% ( 64\/500) Validating SMILES\r[#---------]  13% ( 65\/500) Validating SMILES\r[#---------]  13% ( 66\/500) Validating SMILES\r[#---------]  13% ( 67\/500) Validating SMILES\r[#---------]  14% ( 68\/500) Validating SMILES\r[#---------]  14% ( 69\/500) Validating SMILES\r[#---------]  14% ( 70\/500) Validating SMILES\r[#---------]  14% ( 71\/500) Validating SMILES\r[#---------]  14% ( 72\/500) Validating SMILES\r[#---------]  15% ( 73\/500) Validating SMILES\r[#---------]  15% ( 74\/500) Validating SMILES\r[##--------]  15% ( 75\/500) Validating SMILES\r[##--------]  15% ( 76\/500) Validating SMILES\r[##--------]  15% ( 77\/500) Validating SMILES\r[##--------]  16% ( 78\/500) Validating SMILES\r[##--------]  16% ( 79\/500) Validating SMILES\r[##--------]  16% ( 80\/500) Validating SMILES\r[##--------]  16% ( 81\/500) Validating SMILES\r[##--------]  16% ( 82\/500) Validating SMILES\r[##--------]  17% ( 83\/500) Validating SMILES\r[##--------]  17% ( 84\/500) Validating SMILES\r[##--------]  17% ( 85\/500) Validating SMILES\r[##--------]  17% ( 86\/500) Validating SMILES\r[##--------]  17% ( 87\/500) Validating SMILES\r[##--------]  18% ( 88\/500) Validating SMILES\r[##--------]  18% ( 89\/500) Validating SMILES\r[##--------]  18% ( 90\/500) Validating SMILES\r[##--------]  18% ( 91\/500) Validating SMILES\r[##--------]  18% ( 92\/500) Validating SMILES\r[##--------]  19% ( 93\/500) Validating SMILES\r[##--------]  19% ( 94\/500) Validating SMILES\r[##--------]  19% ( 95\/500) Validating SMILES\r[##--------]  19% ( 96\/500) Validating SMILES\r[##--------]  19% ( 97\/500) Validating SMILES\r[##--------]  20% ( 98\/500) Validating SMILES\r[##--------]  20% ( 99\/500) Validating SMILES\r[##--------]  20% (100\/500) Validating SMILES\r[##--------]  20% (101\/500) Validating SMILES\r[##--------]  20% (102\/500) Validating SMILES\r[##--------]  21% (103\/500) Validating SMILES\r[##--------]  21% (104\/500) Validating SMILES\r[##--------]  21% (105\/500) Validating SMILES\r[##--------]  21% (106\/500) Validating SMILES\r[##--------]  21% (107\/500) Validating SMILES\r[##--------]  22% (108\/500) Validating SMILES\r[##--------]  22% (109\/500) Validating SMILES\r[##--------]  22% (110\/500) Validating SMILES\r[##--------]  22% (111\/500) Validating SMILES\r[##--------]  22% (112\/500) Validating SMILES\r[##--------]  23% (113\/500) Validating SMILES\r[##--------]  23% (114\/500) Validating SMILES\r[##--------]  23% (115\/500) Validating SMILES\r[##--------]  23% (116\/500) Validating SMILES\r[##--------]  23% (117\/500) Validating SMILES\r[##--------]  24% (118\/500) Validating SMILES\r[##--------]  24% (119\/500) Validating SMILES\r[##--------]  24% (120\/500) Validating SMILES\r[##--------]  24% (121\/500) Validating SMILES\r[##--------]  24% (122\/500) Validating SMILES\r[##--------]  25% (123\/500) Validating SMILES\r[##--------]  25% (124\/500) Validating SMILES\r[###-------]  25% (125\/500) Validating SMILES\r[###-------]  25% (126\/500) Validating SMILES\r[###-------]  25% (127\/500) Validating SMILES\r[###-------]  26% (128\/500) Validating SMILES\r[###-------]  26% (129\/500) Validating SMILES\r[###-------]  26% (130\/500) Validating SMILES\r[###-------]  26% (131\/500) Validating SMILES\r[###-------]  26% (132\/500) Validating SMILES\r[###-------]  27% (133\/500) Validating SMILES\r[###-------]  27% (134\/500) Validating SMILES\r[###-------]  27% (135\/500) Validating SMILES\r[###-------]  27% (136\/500) Validating SMILES\r[###-------]  27% (137\/500) Validating SMILES\r[###-------]  28% (138\/500) Validating SMILES\r[###-------]  28% (139\/500) Validating SMILES\r[###-------]  28% (140\/500) Validating SMILES\r[###-------]  28% (141\/500) Validating SMILES\r[###-------]  28% (142\/500) Validating SMILES\r[###-------]  29% (143\/500) Validating SMILES\r[###-------]  29% (144\/500) Validating SMILES\r[###-------]  29% (145\/500) Validating SMILES\r[###-------]  29% (146\/500) Validating SMILES\r[###-------]  29% (147\/500) Validating SMILES\r[###-------]  30% (148\/500) Validating SMILES\r[###-------]  30% (149\/500) Validating SMILES\r[###-------]  30% (150\/500) Validating SMILES\r[###-------]  30% (151\/500) Validating SMILES\r[###-------]  30% (152\/500) Validating SMILES\r[###-------]  31% (153\/500) Validating SMILES\r[###-------]  31% (154\/500) Validating SMILES\r[###-------]  31% (155\/500) Validating SMILES\r[###-------]  31% (156\/500) Validating SMILES\r[###-------]  31% (157\/500) Validating SMILES\r[###-------]  32% (158\/500) Validating SMILES\r[###-------]  32% (159\/500) Validating SMILES\r[###-------]  32% (160\/500) Validating SMILES\r[###-------]  32% (161\/500) Validating SMILES\r[###-------]  32% (162\/500) Validating SMILES\r[###-------]  33% (163\/500) Validating SMILES\r[###-------]  33% (164\/500) Validating SMILES\r[###-------]  33% (165\/500) Validating SMILES\r[###-------]  33% (166\/500) Validating SMILES\r[###-------]  33% (167\/500) Validating SMILES\r[###-------]  34% (168\/500) Validating SMILES\r[###-------]  34% (169\/500) Validating SMILES\r[###-------]  34% (170\/500) Validating SMILES\r[###-------]  34% (171\/500) Validating SMILES\r[###-------]  34% (172\/500) Validating SMILES\r[###-------]  35% (173\/500) Validating SMILES\r[###-------]  35% (174\/500) Validating SMILES\r[####------]  35% (175\/500) Validating SMILES\r[####------]  35% (176\/500) Validating SMILES\r[####------]  35% (177\/500) Validating SMILES\r[####------]  36% (178\/500) Validating SMILES\r[####------]  36% (179\/500) Validating SMILES\r[####------]  36% (180\/500) Validating SMILES\r[####------]  36% (181\/500) Validating SMILES\r[####------]  36% (182\/500) Validating SMILES\r[####------]  37% (183\/500) Validating SMILES\r[####------]  37% (184\/500) Validating SMILES\r[####------]  37% (185\/500) Validating SMILES\r[####------]  37% (186\/500) Validating SMILES\r[####------]  37% (187\/500) Validating SMILES\r[####------]  38% (188\/500) Validating SMILES\r[####------]  38% (189\/500) Validating SMILES\r[####------]  38% (190\/500) Validating SMILES\r[####------]  38% (191\/500) Validating SMILES\r[####------]  38% (192\/500) Validating SMILES\r[####------]  39% (193\/500) Validating SMILES\r[####------]  39% (194\/500) Validating SMILES\r[####------]  39% (195\/500) Validating SMILES\r[####------]  39% (196\/500) Validating SMILES\r[####------]  39% (197\/500) Validating SMILES\r[####------]  40% (198\/500) Validating SMILES\r[####------]  40% (199\/500) Validating SMILES\r[####------]  40% (200\/500) Validating SMILES\r[####------]  40% (201\/500) Validating SMILES\r[####------]  40% (202\/500) Validating SMILES\r[####------]  41% (203\/500) Validating SMILES\r[####------]  41% (204\/500) Validating SMILES\r[####------]  41% (205\/500) Validating SMILES\r[####------]  41% (206\/500) Validating SMILES\r[####------]  41% (207\/500) Validating SMILES\r[####------]  42% (208\/500) Validating SMILES\r[####------]  42% (209\/500) Validating SMILES\r[####------]  42% (210\/500) Validating SMILES\r[####------]  42% (211\/500) Validating SMILES\r[####------]  42% (212\/500) Validating SMILES\r[####------]  43% (213\/500) Validating SMILES\r[####------]  43% (214\/500) Validating SMILES\r[####------]  43% (215\/500) Validating SMILES\r[####------]  43% (216\/500) Validating SMILES\r[####------]  43% (217\/500) Validating SMILES\r[####------]  44% (218\/500) Validating SMILES\r[####------]  44% (219\/500) Validating SMILES\r[####------]  44% (220\/500) Validating SMILES\r[####------]  44% (221\/500) Validating SMILES\r[####------]  44% (222\/500) Validating SMILES\r[####------]  45% (223\/500) Validating SMILES\r[####------]  45% (224\/500) Validating SMILES\r[#####-----]  45% (225\/500) Validating SMILES\r[#####-----]  45% (226\/500) Validating SMILES\r[#####-----]  45% (227\/500) Validating SMILES\r[#####-----]  46% (228\/500) Validating SMILES\r[#####-----]  46% (229\/500) Validating SMILES\r[#####-----]  46% (230\/500) Validating SMILES\r[#####-----]  46% (231\/500) Validating SMILES\r[#####-----]  46% (232\/500) Validating SMILES\r[#####-----]  47% (233\/500) Validating SMILES\r[#####-----]  47% (234\/500) Validating SMILES\r[#####-----]  47% (235\/500) Validating SMILES\r[#####-----]  47% (236\/500) Validating SMILES\r[#####-----]  47% (237\/500) Validating SMILES\r[#####-----]  48% (238\/500) Validating SMILES\r[#####-----]  48% (239\/500) Validating SMILES\r[#####-----]  48% (240\/500) Validating SMILES\r[#####-----]  48% (241\/500) Validating SMILES\r[#####-----]  48% (242\/500) Validating SMILES\r[#####-----]  49% (243\/500) Validating SMILES\r[#####-----]  49% (244\/500) Validating SMILES\r[#####-----]  49% (245\/500) Validating SMILES\r[#####-----]  49% (246\/500) Validating SMILES\r[#####-----]  49% (247\/500) Validating SMILES\r[#####-----]  50% (248\/500) Validating SMILES\r[#####-----]  50% (249\/500) Validating SMILES\r[#####-----]  50% (250\/500) Validating SMILES\r[#####-----]  50% (251\/500) Validating SMILES\r[#####-----]  50% (252\/500) Validating SMILES\r[#####-----]  51% (253\/500) Validating SMILES\r[#####-----]  51% (254\/500) Validating SMILES\r[#####-----]  51% (255\/500) Validating SMILES\r[#####-----]  51% (256\/500) Validating SMILES\r[#####-----]  51% (257\/500) Validating SMILES\r[#####-----]  52% (258\/500) Validating SMILES\r[#####-----]  52% (259\/500) Validating SMILES\r[#####-----]  52% (260\/500) Validating SMILES\r[#####-----]  52% (261\/500) Validating SMILES\r[#####-----]  52% (262\/500) Validating SMILES\r[#####-----]  53% (263\/500) Validating SMILES\r[#####-----]  53% (264\/500) Validating SMILES\r[#####-----]  53% (265\/500) Validating SMILES\r[#####-----]  53% (266\/500) Validating SMILES\r[#####-----]  53% (267\/500) Validating SMILES\r[#####-----]  54% (268\/500) Validating SMILES\r[#####-----]  54% (269\/500) Validating SMILES\r[#####-----]  54% (270\/500) Validating SMILES\r[#####-----]  54% (271\/500) Validating SMILES\r[#####-----]  54% (272\/500) Validating SMILES\r[#####-----]  55% (273\/500) Validating SMILES\r[#####-----]  55% (274\/500) Validating SMILES\r[######----]  55% (275\/500) Validating SMILES\r[######----]  55% (276\/500) Validating SMILES\r[######----]  55% (277\/500) Validating SMILES\r[######----]  56% (278\/500) Validating SMILES\r[######----]  56% (279\/500) Validating SMILES\r[######----]  56% (280\/500) Validating SMILES\r[######----]  56% (281\/500) Validating SMILES\r[######----]  56% (282\/500) Validating SMILES\r[######----]  57% (283\/500) Validating SMILES\r[######----]  57% (284\/500) Validating SMILES\r[######----]  57% (285\/500) Validating SMILES\r[######----]  57% (286\/500) Validating SMILES\r[######----]  57% (287\/500) Validating SMILES\r[######----]  58% (288\/500) Validating SMILES\r[######----]  58% (289\/500) Validating SMILES\r[######----]  58% (290\/500) Validating SMILES\r[######----]  58% (291\/500) Validating SMILES\r[######----]  58% (292\/500) Validating SMILES\r[######----]  59% (293\/500) Validating SMILES\r[######----]  59% (294\/500) Validating SMILES\r[######----]  59% (295\/500) Validating SMILES\r[######----]  59% (296\/500) Validating SMILES\r[######----]  59% (297\/500) Validating SMILES\r[######----]  60% (298\/500) Validating SMILES\r[######----]  60% (299\/500) Validating SMILES\r[######----]  60% (300\/500) Validating SMILES\r[######----]  60% (301\/500) Validating SMILES\r[######----]  60% (302\/500) Validating SMILES\r[######----]  61% (303\/500) Validating SMILES\r[######----]  61% (304\/500) Validating SMILES\r[######----]  61% (305\/500) Validating SMILES\r[######----]  61% (306\/500) Validating SMILES\r[######----]  61% (307\/500) Validating SMILES\r[######----]  62% (308\/500) Validating SMILES\r[######----]  62% (309\/500) Validating SMILES\r[######----]  62% (310\/500) Validating SMILES\r[######----]  62% (311\/500) Validating SMILES\r[######----]  62% (312\/500) Validating SMILES\r[######----]  63% (313\/500) Validating SMILES\r[######----]  63% (314\/500) Validating SMILES\r[######----]  63% (315\/500) Validating SMILES\r[######----]  63% (316\/500) Validating SMILES\r[######----]  63% (317\/500) Validating SMILES\r[######----]  64% (318\/500) Validating SMILES\r[######----]  64% (319\/500) Validating SMILES\r[######----]  64% (320\/500) Validating SMILES\r[######----]  64% (321\/500) Validating SMILES\r[######----]  64% (322\/500) Validating SMILES\r[######----]  65% (323\/500) Validating SMILES\r[######----]  65% (324\/500) Validating SMILES\r[#######---]  65% (325\/500) Validating SMILES\r[#######---]  65% (326\/500) Validating SMILES\r[#######---]  65% (327\/500) Validating SMILES\r[#######---]  66% (328\/500) Validating SMILES\r[#######---]  66% (329\/500) Validating SMILES\r[#######---]  66% (330\/500) Validating SMILES\r[#######---]  66% (331\/500) Validating SMILES\r[#######---]  66% (332\/500) Validating SMILES\r[#######---]  67% (333\/500) Validating SMILES\r[#######---]  67% (334\/500) Validating SMILES\r[#######---]  67% (335\/500) Validating SMILES\r[#######---]  67% (336\/500) Validating SMILES\r[#######---]  67% (337\/500) Validating SMILES\r[#######---]  68% (338\/500) Validating SMILES\r[#######---]  68% (339\/500) Validating SMILES\r[#######---]  68% (340\/500) Validating SMILES\r[#######---]  68% (341\/500) Validating SMILES\r[#######---]  68% (342\/500) Validating SMILES\r[#######---]  69% (343\/500) Validating SMILES\r[#######---]  69% (344\/500) Validating SMILES\r[#######---]  69% (345\/500) Validating SMILES\r[#######---]  69% (346\/500) Validating SMILES\r[#######---]  69% (347\/500) Validating SMILES\r[#######---]  70% (348\/500) Validating SMILES\r[#######---]  70% (349\/500) Validating SMILES\r[#######---]  70% (350\/500) Validating SMILES\r[#######---]  70% (351\/500) Validating SMILES\r[#######---]  70% (352\/500) Validating SMILES\r[#######---]  71% (353\/500) Validating SMILES\r[#######---]  71% (354\/500) Validating SMILES\r[#######---]  71% (355\/500) Validating SMILES\r[#######---]  71% (356\/500) Validating SMILES\r[#######---]  71% (357\/500) Validating SMILES\r[#######---]  72% (358\/500) Validating SMILES\r[#######---]  72% (359\/500) Validating SMILES\r[#######---]  72% (360\/500) Validating SMILES\r[#######---]  72% (361\/500) Validating SMILES\r[#######---]  72% (362\/500) Validating SMILES\r[#######---]  73% (363\/500) Validating SMILES\r[#######---]  73% (364\/500) Validating SMILES\r[#######---]  73% (365\/500) Validating SMILES\r[#######---]  73% (366\/500) Validating SMILES\r[#######---]  73% (367\/500) Validating SMILES\r[#######---]  74% (368\/500) Validating SMILES\r[#######---]  74% (369\/500) Validating SMILES\r[#######---]  74% (370\/500) Validating SMILES\r[#######---]  74% (371\/500) Validating SMILES\r[#######---]  74% (372\/500) Validating SMILES\r[#######---]  75% (373\/500) Validating SMILES\r[#######---]  75% (374\/500) Validating SMILES\r[########--]  75% (375\/500) Validating SMILES\r[########--]  75% (376\/500) Validating SMILES\r[########--]  75% (377\/500) Validating SMILES\r[########--]  76% (378\/500) Validating SMILES\r[########--]  76% (379\/500) Validating SMILES\r[########--]  76% (380\/500) Validating SMILES\r[########--]  76% (381\/500) Validating SMILES\r[########--]  76% (382\/500) Validating SMILES\r[########--]  77% (383\/500) Validating SMILES\r[########--]  77% (384\/500) Validating SMILES\r[########--]  77% (385\/500) Validating SMILES\r[########--]  77% (386\/500) Validating SMILES\r[########--]  77% (387\/500) Validating SMILES\r[########--]  78% (388\/500) Validating SMILES\r[########--]  78% (389\/500) Validating SMILES\r[########--]  78% (390\/500) Validating SMILES\r[########--]  78% (391\/500) Validating SMILES\r[########--]  78% (392\/500) Validating SMILES\r[########--]  79% (393\/500) Validating SMILES\r[########--]  79% (394\/500) Validating SMILES\r[########--]  79% (395\/500) Validating SMILES\r[########--]  79% (396\/500) Validating SMILES\r[########--]  79% (397\/500) Validating SMILES\r[########--]  80% (398\/500) Validating SMILES\r[########--]  80% (399\/500) Validating SMILES\r[########--]  80% (400\/500) Validating SMILES\r[########--]  80% (401\/500) Validating SMILES\r[########--]  80% (402\/500) Validating SMILES\r[########--]  81% (403\/500) Validating SMILES\r[########--]  81% (404\/500) Validating SMILES\r[########--]  81% (405\/500) Validating SMILES\r[########--]  81% (406\/500) Validating SMILES\r[########--]  81% (407\/500) Validating SMILES\r[########--]  82% (408\/500) Validating SMILES\r[########--]  82% (409\/500) Validating SMILES\r[########--]  82% (410\/500) Validating SMILES\r[########--]  82% (411\/500) Validating SMILES\r[########--]  82% (412\/500) Validating SMILES\r[########--]  83% (413\/500) Validating SMILES\r[########--]  83% (414\/500) Validating SMILES\r[########--]  83% (415\/500) Validating SMILES\r[########--]  83% (416\/500) Validating SMILES\r[########--]  83% (417\/500) Validating SMILES\r[########--]  84% (418\/500) Validating SMILES\r[########--]  84% (419\/500) Validating SMILES\r[########--]  84% (420\/500) Validating SMILES\r[########--]  84% (421\/500) Validating SMILES\r[########--]  84% (422\/500) Validating SMILES\r[########--]  85% (423\/500) Validating SMILES\r[########--]  85% (424\/500) Validating SMILES\r[#########-]  85% (425\/500) Validating SMILES\r[#########-]  85% (426\/500) Validating SMILES\r[#########-]  85% (427\/500) Validating SMILES\r[#########-]  86% (428\/500) Validating SMILES\r[#########-]  86% (429\/500) Validating SMILES\r[#########-]  86% (430\/500) Validating SMILES\r[#########-]  86% (431\/500) Validating SMILES\r[#########-]  86% (432\/500) Validating SMILES\r[#########-]  87% (433\/500) Validating SMILES\r[#########-]  87% (434\/500) Validating SMILES\r[#########-]  87% (435\/500) Validating SMILES\r[#########-]  87% (436\/500) Validating SMILES\r[#########-]  87% (437\/500) Validating SMILES\r[#########-]  88% (438\/500) Validating SMILES\r[#########-]  88% (439\/500) Validating SMILES\r[#########-]  88% (440\/500) Validating SMILES\r[#########-]  88% (441\/500) Validating SMILES\r[#########-]  88% (442\/500) Validating SMILES\r[#########-]  89% (443\/500) Validating SMILES\r[#########-]  89% (444\/500) Validating SMILES\r[#########-]  89% (445\/500) Validating SMILES\r[#########-]  89% (446\/500) Validating SMILES\r[#########-]  89% (447\/500) Validating SMILES\r[#########-]  90% (448\/500) Validating SMILES\r[#########-]  90% (449\/500) Validating SMILES\r[#########-]  90% (450\/500) Validating SMILES\r[#########-]  90% (451\/500) Validating SMILES\r[#########-]  90% (452\/500) Validating SMILES\r[#########-]  91% (453\/500) Validating SMILES\r[#########-]  91% (454\/500) Validating SMILES\r[#########-]  91% (455\/500) Validating SMILES\r[#########-]  91% (456\/500) Validating SMILES\r[#########-]  91% (457\/500) Validating SMILES\r[#########-]  92% (458\/500) Validating SMILES\r[#########-]  92% (459\/500) Validating SMILES\r[#########-]  92% (460\/500) Validating SMILES\r[#########-]  92% (461\/500) Validating SMILES\r[#########-]  92% (462\/500) Validating SMILES\r[#########-]  93% (463\/500) Validating SMILES\r[#########-]  93% (464\/500) Validating SMILES\r[#########-]  93% (465\/500) Validating SMILES\r[#########-]  93% (466\/500) Validating SMILES\r[#########-]  93% (467\/500) Validating SMILES\r[#########-]  94% (468\/500) Validating SMILES\r[#########-]  94% (469\/500) Validating SMILES\r[#########-]  94% (470\/500) Validating SMILES\r[#########-]  94% (471\/500) Validating SMILES\r[#########-]  94% (472\/500) Validating SMILES\r[#########-]  95% (473\/500) Validating SMILES\r[#########-]  95% (474\/500) Validating SMILES\r[##########]  95% (475\/500) Validating SMILES\r[##########]  95% (476\/500) Validating SMILES\r[##########]  95% (477\/500) Validating SMILES\r[##########]  96% (478\/500) Validating SMILES\r[##########]  96% (479\/500) Validating SMILES\r[##########]  96% (480\/500) Validating SMILES\r[##########]  96% (481\/500) Validating SMILES\r[##########]  96% (482\/500) Validating SMILES\r[##########]  97% (483\/500) Validating SMILES\r[##########]  97% (484\/500) Validating SMILES\r[##########]  97% (485\/500) Validating SMILES\r[##########]  97% (486\/500) Validating SMILES\r[##########]  97% (487\/500) Validating SMILES\r[##########]  98% (488\/500) Validating SMILES\r[##########]  98% (489\/500) Validating SMILES\r[##########]  98% (490\/500) Validating SMILES\r[##########]  98% (491\/500) Validating SMILES\r[##########]  98% (492\/500) Validating SMILES\r[##########]  99% (493\/500) Validating SMILES\r[##########]  99% (494\/500) Validating SMILES\r[##########]  99% (495\/500) Validating SMILES\r[##########]  99% (496\/500) Validating SMILES\r[##########]  99% (497\/500) Validating SMILES\r[##########] 100% (498\/500) Validating SMILES\r[##########] 100% (499\/500) Validating SMILES\r[##########] 100% (500\/500) Validating SMILES\n","truncated":false}}
%---
%[output:7479bad4]
%   data: {"dataType":"text","outputData":{"text":"[16:34:19][INFO]  Valid SMILES: 500 \/ 500\n","truncated":false}}
%---
%[output:835ae760]
%   data: {"dataType":"text","outputData":{"text":"[16:34:19][INFO]  SMILES length: min=3  median=38  max=260  mean=45.7\n","truncated":false}}
%---
%[output:70299144]
%   data: {"dataType":"text","outputData":{"text":"[16:34:19][INFO]  Truncated sequences (> 98 characters): 3.8%\n","truncated":false}}
%---
%[output:9d460a4a]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeydTWxlyXXfj\/Q4Q7JXbTRIDgEhoIiRd4wHsyEBA5StjT0WCDgLG2kO4OHCyMLWgEgAQSsjWdCLiIJlYDZZMAEkIBS0NSFk4wTITg0ZMWQmgAMDzIJMkyYcLxyRbKUZ0vy\/7tOquX3fx\/1479a99RvMn1V1qurUqV9d3nvmPpLzxXv+gQAEIAABCEAAAi0j8EXjHwhAAAIQgAAEChJgeNMESGCaPgHWhwAEIAABCECgMAESmMLImAABCECgeQJEAIHUCZDApH4FsH8IQAACEIBACwmQwLTw0AgZAs0TIAIIQAACzRIggWmWP6tDAAIQgAAEIFCCAAlMCWhMaZ4AEUAAAhCAQNoESGDSPn92DwEIQAACEGglARKYUsfGJAhAAAIQgAAEmiRAAtMkfdaGAAQg8EBgdXX14Wu8\/8YeX7zkiOwtAjUaSGBqhImruAjopptVNkL1Z21l2+7Ly7J+wnl1+gr9DqsPW1N9Wbkv2b2eV3q\/ylB5Y2ULx4R19UmhzeuyD5LGDOqr215lrUFzB9nD2DUmT3ljQpvXfa63KSEQMwESmJhPh9gqEzg5ObFQukEXdVpmTtE1NH5a62itQVIM4pXX733qDyW7jw\/rblMZ2jVXNi9VHySNyUpj5S9rV1t29U9bVdbVXMUexixb2C5Sl6+sfL78ep\/qblep9qA+2dWvcS0X4XeIAAlMhw6TrYwmkL0Rqz161ngj6vTlK07Cp\/umjJeAzn1QwiB7nkbtRnPk18epLpvaKtVWXVJdNtURBGIlQAIT68kQ11QIhDdp1V2+uNqqq5S87qXbvK1Skt2ltqS2ylBuC0uva1y2rrZL\/ZLaXqouqT1I6g\/l42RT3UvVQ\/lDLdsvu49TPduvtuw+po5S\/uRXCv3JHrYH1TUvlI+TTXWVLrVdoU112cPS67JLarvUthq+aI95cte+nkq3UUKgiwRIYLp4quypMAHd7MOHgtpyIpuXXldb\/WpLamclu0tjs\/3ZtsbKplJSPZR8yB5KNh+j+qA+H6MyO05zZFOf6mGpelYaI2mOlO2vu601QoX+FYfk\/WHfsLrGa14o2XyO6nl9od3rmqOxXnpdbR8jm6S27OOqzBz51jxX0TU1H0GgLQRIYNpyUsQ5UQK64Yc3e7WHLTiqf9jcSfSNGU9tS2s9KWRWm\/PAkdYIFXS9qXp\/kVg0NtQbZw8V+Xso3vpXdp+j+lsDMoZxxmSmjNX0GLKlJmfXVFvj1Icg0DUCJDBdO1H2U5qA3+y54ecjzOPizMIZoU1z1A7766jLb9aP1smzZ8eprbFZyT5M8u1zho2rs0\/rad3Qp2x5CsdQh0AKBEhgUjjlWPYYQRx6GOjmnw1FdtnUJ3lbtklpGmtMKvau+R33LDTOVReDUdfbqP4wDsWWbWu+bCrDftVlG9Wn\/nCs2ggCMRDoXAKjbzQpC1c2aVx7dhztdhLQmYfyG3Z2N7IPGhf2ZecNauf5Cv2oX+1wvtqyS6Fd9bBP\/ZJs6isizdHcULKN40Pjwnlelz07Xzb1q8z2yS5bWKoeSv1SaPO67PLr7bCUXf3DpDHhHNVlGzbH+zTOpXmhXW3JbXWWWnMcfxqnGFxqh\/PULtMX+qAOgVgIdCqB0TemvkEl1R2y6icnJ\/2\/B6L6KLv3U7abgK6DrLI7Ur\/bVHe5zcvQrrrbw9LtKkNlx3if7KqrdKkthe2wrj5XaPe6lxrj9WypvlBhv+xhO1tXf1Y+RnavqxzUln2UfH7eOPVJw\/rUn5XGu031UKHd615qnOoqdf9wqS27S21JbS9Vd+XZwj75VXvQuEF2zQmlca7Q7vWifYpLc3w+JQRiIdCpBCYWqMQBAQh0k4Ae5K66dyi\/dfusw1+scdWxN3yMSyDOcZ1KYPhGi\/MiIyoIQAACEIBA3QQ6lcDUDQd\/EIAABCDQPAEigEAegU4mMHV\/Znt2dmYIBlwDXANcA1wDbbwG8h7+XbB1LoGZRPLyzW9+0zY3NxEMorsG\/tmv\/qp958MPTSXX6KS+R\/HLtdXua+Dp06f9\/wjvQtIS7qFTCUzdyYtAKdt+9uyZ7e\/v2+HhYSXt7u7KZS2+qsbShvnwGn29ffZHf2T\/+pd\/2T777DOD12he4XUPL3iF10Pd9ViuL8WhZ1j\/4dOxL51KYHQ2SmJcakv64V63qS6bpHqeXX1Zra+v28bGRiXJh\/yqrOorhfniBK8NG3rWD9flL\/3SL\/WvS3gV+\/6EF7yGfm915H7v17nupV1TpxIYJSShwsNye2hTfZBdfQgCEIAABCAAgTgJdCqBiRPxL6J677337Pd+7\/dM5S+ssdeai0+c4DWC\/9qa2dGR2eJi\/7qC1wheQTfXVwBjjCq8xoAUDIFXAGNCVRKYCYHNc6sL+pNPPsnrwpZDAF4PUL7wBbOsLP8feOVzGWSF1yAy+XZ45XMZZIXXIDL12aNPYOrbKp4g0DICSlzu782yatk2CBcCEIDAJAiQwEyCKj4hAAEIQAACzRLo\/OokMJ0\/YjbYWgJ686K3MK3dAIFDAAIQmBwBEpjJscUzBIoTUMISSh7CtuqyuY6Pzba2zC4v3UIJgTgIEAUEJkyABGbCgHEPgUIE9NZllAo5ZDAEIACBbhIggenmubKrLhDIvm3RnvJssqMsAdoQgEDHCZDAdPyA2V4LCShJkRS6ylB6OyM7ggAEIJA4ARKYxC8Atj8hAlXcKkmR5ENlKNkQBCAAAQgYCQwXAQRiJaDEJdbYiAsCEIBAwwRIYBo+gAktj9suENBHR9l95NmyY2hDAAIQSIAACUwCh8wWW0xACYukLajUWxmVaiMIQAACCROYTAKTMFC2DoFaCShhqdUhziAAAQh0gwAJTDfOsbZdnJ2dWV2qLSgcQQACEEiEANscnwAJzPisOj9Sicu\/+Ma\/ss3NzVr0W7\/9u\/1kqPPgJrVBvX3xj4vCUnZfc23N7OjIbHHRLZQQgAAEkiBAApPEMY+3SSUwf\/1Xf2Ff\/fhb9vVPv1tJH370icnXeCszaiABJStZDRxMBwSqEmA+BNpDoJMJzOrq6lsnIJuU7ZBNytpTbr\/3lQ9suare\/yBlhPXtXW9esqrPO54gAAEItJZA5xKYvGREtpOTE5NU99NSXTZJdbdTQiAKAkpcsm9f1I4iuMkEgVcIQAAC4xLoXAKjZGTczTMOAhCAAAQgAIF2EuhcAtPOYyDqOAhEFoXetugtTGRhEQ4EIACBGAgkkcDorYw+IpJUjwE8MUBgJAFPXlSGCiceH5ttbZldXoZW6hCAAAQ6TyCJBMYTFyUvqpc5Vf2Gjuv29tYmoaZ9Opf7uzu7qyj31fSeWr3+y5d2m6fg+rt\/eEsj9ccF9lbvm3108v7CNTm954Y\/q1T6vbiLZRIJTB0Ht729\/eZvo+zt7dnp6Wlh6WK6uLgoPK\/MWmXmKDaxur6+saurq0q6vrmWKzs\/Py+939h5lWFcdM7MO++YpHlequ56\/vy53dzcmEp4FfuehBe8\/PtoEmWT19fBwcGb55WeXf2bcQe\/BAlMB3dX45b29\/ft8PCwr52dHVteXi6spaUlW1hYKDyvzFpl5jx+\/LhPbG5uzubn5ytp9t3Zvq8q+42dVxnGReZ8eXXVXjwkJwKpearLprrryZMnNjs7a4uLi5Y6L2cybgmvYvcweLWHl55R\/rza3d3VLaSTSiKB8Y+O9PGR6n6Sqssmqe72vHJ9fd02Njb6WllZMT3ki0pJgR42RedNc7z23pvp2czMTCX1ej25KsXJ99sGXh7rJEoBlF8vs3W1JbGee51wxn59Kd5YlPr1VfQc4DU3+H728B99WZ5N8tIzyp9XenbpHtJFdTKByUtGZJOyhyiblLXThgAEIAABCEAgXgKdTGDixU1kEChA4P7eTL99ZA\/\/qJRke2jyLwQCAlQhkCQBEpgkj51Nt4aAEpZQrQmcQCEAAQhMlgAJzGT54h0CxQjoLcsoFfM4+dGsAAEIQKABAiQwDUBnSQgMJBC+bRlUHziZDghAAALpECCBSeesu7pT9gUBCEAAAgkSIIFJ8NDZcocIrK2ZHR2ZLS52aFNsBQIQgMBoAiQwoxkNH0EvBCAAAQhAAAJTJ0ACM3XkLAgBCEAAAhCAQFUCJDBVCTIfAhCAAAQgAIGpEyCBmTpyFoRAAQL+K9WaorpKBAEI1EAAF20nQALT9hMk\/u4SUMKiX6X2Haoum7dVHh+bbW2ZXV6qhSAAAQgkQ4AEJpmjZqMQgEBMBIgFAhCoRoAEpho\/ZkMAAhCAAAQg0AABEpgGoLMkBMYiEH5kpI+OJNnGmjxqEP0QgAAE2k2ABKbd50f0XSeghCVU1\/fL\/iAAAQiMSYAEZkxQDKuXAN7GJKC3Lj40rLuNEgIQgECiBEhgEj14tt0CAkpY9PbFQ1VdNm9TQgACEEiYQKIJTMInztYhAAEIQAACHSDQyQRmdXX1raORTcp2yCZl7bQhAAEIQAACEMgQiKjZuQQmLxmR7eTkxCTVnb\/qskmqu50SAlEQ8I+M9LGRS7YogiMICEAAAs0S6FwCo2RkGNJR\/cPm0geBqRNQwhIqG8DamtnRkdniYraHNgS6SIA9QeANgc4lMG92lqnoDYuUMdOEQNwE\/M1LWMYdMdFBAAIQmAqBZBIYvXmRSGKmcl2xSB0ElLSEb1+8XodvfJQjwCwIQCAaAskkMFWJn52dmev29ta6KGd0f3dndxXlvrrIaVp7EsNprcU63fye5lzTPFd\/VqnUfaSrIoEZ82S3t7dtc3Ozr729PTs9PS0sXUwXFxeF55VZq8wcxSYc19c3dnV1VUnXN9dyZefn56X3GzuvMoyLzPlfJyc28847Ib+h9dR5FWGrsfAqdg+DV3t4HRwc9J9Vembp2dW\/GXfwCwnMmIe6v79vh4eHfe3s7Njy8nJhLS0t2cLCQuF5ZdYqM+fx48d9GnNzczY\/P19Js+\/O9n1V2W\/svMowLjLny6\/\/HIDKUIN8pM5rEJdBdngVu4fBqz289Izy59Xu7m7\/XtzFL0kkMP6zL\/r5F9X9IFWXTVLd7Xnl+vq6bWxs9LWysmJ6yBeVkoLZ2dlSc4uuVXa89t6b6dnMzMzbKmDr9XpyVWmvbeBVlvM488x\/5iVTfm7u3\/yNzf3O79jcP\/xDP+GM\/fr6XOwPiXKT7dSvr6Ls4TVX6H7WJC89o\/x5pWdX\/2bcwS+dTGDykhHZpOwZyiZl7bQhEAUB\/SCvpGC8VB1BAAIQSJxAmxKYxI+K7SdHQAmL3r74xlWXzduUEIAABBImQAKT8OGzdQhAAAIQSIFAN\/dIAtPNc2VXEIAABCAAgU4TIIHp9PGyuVYTCD8y0kdHkmyt3hTBp0iAPUNgEgRIYCZBFZ8QqIuAEpZQdfnFDwQgAIGWEyCBafkBEn6HCeiNS546vOXJbA2vEIBAFwmQwHTxVNlTNwiEb15U1668VB1BAAIQSJgACUzCh8\/Wp0OgtlWUvOiNq6Jg6wAAEABJREFUTG0OcQQBCECgvQRIYNp7dkQOAQhAAAIQSJYACUznj54NtpaA3rZkpbcw4YbW1syOjswWF0MrdQhAAAKdJ0AC0\/kjZoOtJaBkJavWbobAIQABCNRLYOIJTL3h4g0CCRHIvn3JthNCwVYhAAEIZAmQwGSJ0IZATATy3sC4LaY4iQUCEKibAP5GECCBGQGIbghAAAIQgAAE4iNAAhPfmRARBMYncHxstrVldnk5\/hxGQmAcAoyBQOQESGAiPyDCS5iAPirK\/tyLbAkjYesQgAAEnAAJjJOghECMBJSwhIoxxsnEhFcIQAACQwmQwAzFQycEGibgb2AUhuoqEQQgAAEIWCcTmNXV1dyjzbPLJuVOwJgugRh2roRFb188FtVl8zYlBCAAgYQJdC6BGZSM5NllOzk5MUn1hK8Dtg4BCEAAAhBoFYHOJTBKRlp1AvnBYoUABCAAAQhAYAiBziUwQ\/ZKFwTaRSD8yEgfHUmytWsXRAsBCEBgIgTyE5iJLNWcU308VPXNzNnZmblub2+ti\/ITur+7s7uKcl9d5DTVPb18abehMtfe\/UNCI\/XHZPqmGidrd\/KewDXUznu9P6tU+r24i2USCUwdB7e9vW2bm5t97e3t2enpaWHpYrq4uCg8r8xaZeYoNrG6vr6xq6urSrq+uZYrOz8\/L73f2HmVYVx0zsw777zhF9bdz\/Pnz+3m5sZUwqvY9yS84OXfR3WW7qvJ6+vg4KD\/rNIzS8+u\/s24g1+SSWD0Fkbn56XqRbS\/v2+Hh4d97ezs2PLycmEtLS3ZwsJC4Xll1ioz5\/Hjx30kc3NzNj8\/X0mz7872fVXZb+y8yjAuMufLq6v24iE50Ryvq1Tb9eTXfs2++KMf2eLamqXOy5mMW8Kr2D0MXu3hpWeUP692d3f79+IufkkigdHHR5IO0EvVi2h9fd02Njb6WllZMT3ki0pJwezsbKm5RdcqO15MejM9m5mZqaRerydXlfbaBl5lOY8zTwB9nNe9dHtYps4rZDFOvZu85ip9zw3jBq9ibJvkpWeUP6\/07NJ9o4tKIoEZdHBKZvRGRlJ90DjsEGiUAD+82yh+FocABOIk0MkEZlAykmeXTYrzeIgqaQL392Zh8hLWLc5\/iAoCEIDAtAh0MoGZFjzWgcDECSiJ8UXCutsoIQABCCRKgAQm0YPv5rbZFQQgAAEIpEKABCaVk2af3SRwfGy2tWV2ednN\/bErCEAAAgMIkMAMAFPGzBwIQAACEIAABKZDgARmOpxZBQIQgAAEIACBfAKlrCQwpbAxCQJTIqDfPMpqSkuzDAQgAIGYCZDAxHw6xJY2ASUu+s2jrNKmwu4hUD8BPLaSAAlMK4+NoJMgoMRFSUwSm2WTEIAABIoRIIEpxovREJgeAU9eVIaaXgSsNB0CrAIBCJQgQAJTAhpTIDA1AnoLk9XUFmchCEAAAvESIIGJ92yILHUCSlz05mXSHPAPAQhAoIUESGBaeGiEnAgBT15Uhkpk+2wTAhCAwDACJDDD6NA3DQKsMYiA3sDkadB47BCAAAQSIkACk9Bhs9UOElhbMzs6Mltc7ODm2BIEIACBwQRIYAazoQcCzRIIPzYK681GxeoQgAAEoiBAAhPFMRAEBHIIZD8+0hDZVCIIQAACDRNoenkSmKZPgPUhMC4BJS96EzPueMZBAAIQ6DCBTiYwq6urbx2ZbFK2QzYpa6cNAQhAAAIxEyC21Al0LoHJS0ZkOzk5MUl1P3TVZZNUdzslBKIgoLctWektTBjc8bHZ1pbZ5WVopQ4BCECg8wQ6l8AoGen8qbHBNAgoWckqjZ23YpcECQEINEugcwlMHk6Smjwq2FpBIPsGRu1WBE6QEIAABCZLIIkEZrII8Q6BCRFQspJ9A6N2fzm+QAACEEibQFIJjH7OpezbmLOzM3Pd3t5aF+XfCvd3d3ZXUe6ri5ymtqeXL80ekphh690\/JDTS7cPYYePo6+b3LOfKueZdA\/6sUmkd\/ieZBKZK8qLz397ets3Nzb729vbs9PS0sHQxXVxcFJ5XZq0ycxSb9np9fWNXV1dDNar\/+uZaruz8\/Lz0fmPnVYZxkTkz77zTZ6gyVOjj+fPndnNzYypT5xVyGacOr2L3MHi1h9fBwUH\/WaVnlp5d\/RtJB78kkcBUTV507vv7+3Z4eNjXzs6OLS8vF9bS0pItLCwUnldmrTJzHj9+rK3a3Nyczc\/PV9Lsu7N9X1X2GzuvMoyLzBHAFw\/JSVahjydPntjs7KwtLi5a6rxCLuPU4VXsHgav9vDSM8qfV7u7u7qVdFItTWCKn4WSGJfP1sdJblPd7Xnl+vq6bWxs9LWystJ\/yOtBX0RKCvSwKTJn2mO1995Mz2ZmZiqp1+vJVSlOvuc28PJYJ1Haw8dDcw+J5CjfYq1xqfMaxSnbD6+5Qt+f8GoPLz2j\/HmlZ1f\/ZtzBL51MYLLJiNqhwnN0e2ijDoEoCHzhC6\/CUBnqlZWvEIAABIoT6NCMTiYwHToftpIygYc3MHoL85ZSZsLeIQABCLwmQALzGgQFBFpJYG3N7OjIbHGxleETdHIE2DAEaiNAAlMbShxBoAYC+qjI3aieJ++nhAAEIJAwARKYhA+frUdIQB8beViq58n7KYsTYAYEINAZAiQwnTlKNgIBCEAAAhBIhwAJTDpnzU6bJ1AsAn18lJ2RZ8uOoQ0BCEAgAQLRJjD6+yxZ\/nm27BjaEOgMAX18FCYsqsvWmQ2yEQhAAALlCUSbwJTfEjMHEqCjfQSUsChxkVTP7uD42Gxry+zyMttDGwIQgECnCUSXwOgtiyTqKkPpj87JjiCQDAFPXJS8qJ7MxtkoBCAAgeEEppnADI\/kda+SFElNlaFkQxBIhoASFiUuvmHVZfM2JQQgAIGECUSXwPhZKHHxOiUEkiSghCW78TxbdgxtCECgYwTYTh6BaBMYBRt+fOR12REEkiGgNy5ZJbN5NgoBCEBgMIFoExglLHoLk9XgrdADgY4RUOLib1xUSh3bIttpBwGihECMBKJNYGKERUwQgAAEIAABCMRBgAQmjnMgCghAYCABOiAAAQi8TSDaBEYfHeljpLdDxtImAmdnZ1ZWFxcXJvn8Nu27llj9IyOV+jhJUr0W5ziBAAQg0G4C0SYwnryoDNVu3OlFv729bZubm6X0ta99zT7++GNTKR9Pnz7tJ0PTphjFekpcpCiCIQgIQAACzROINoHRG5g8jYNMCU92nGzSuPbsONrlCHz142\/Z1z\/9bin95h98x3799\/\/YPvrGn9iHH31iz549KxdEm2bpLcsotWk\/xAoBCEBgQgSiTWCUbORpFAfNyY6RzZMh1b1f9Ty798dRtjuK977ygS2X1Hvv\/4otfnnNlh\/K5fc\/aDeIcaMP37KonqfQ19qa2dGR2eJiaKUOAQhAoPMEok1gPLHwUiehusphGmfMsPn0QaBxAp60hG9iGg+KACAAAQjERWBkAhNLuEpM9MYklniIAwITJ+CJjEpPZia+KAtAAAIQaAeB1iQw7cBJlBCokYAnLSqVxEg1uscVBCAwUQI4nzABEpgxAfuv8qq8vb21LspR3N\/d2V1VvX7YVvF1\/+DD4\/DYusg9uydTwvKg25cv7Y06es1l9067m\/cWznW656rnlMvvnV0so01g9HFRVvoYqalDCH8deG9vz05PTwtLF5T+rkmZudOYo9jE9\/r6xq6urirpxYsbubKqvm5uXsVyfXPd93d+fl6Y+zTY1bXGzDvv9PepL6rnKVzrb\/\/8z+3\/\/cZv2PO\/\/Mv+r5jrDMN+6oO\/T2P\/fqx8diXuUcPWhNfgaymPW5O8Dg4O3vzpCj27dD\/poqJNYJSsZNXkAezv79vh4WFfOzs7try8XFhLS0u2sLBQeF6ZtcrMefz4cR\/x3Nyczc\/PV9Lsu7O1+FIsjx49MvcXM78yzLNzXjwkbKMUznny5InNzs7a4uKixX59hXHHUIdXsXsYvNrDS88of17t7u7278Vd\/BJtAiPY2TcwspWREiH3pbr7UD3P7v1hub6+bhsbG32trKyYHqxFpaRAD5ui86Y5XnvuzfRsZmamknq9nlxZr4Kv3oOPUHI4TRZtWUuM5l4nnBFdX6W+R6bJvA3fj9PkMWoteM0Vuqab5KVnlD+v9OzSvbOLijaBUWKhBCOUbOMcguZkx8kmjWvPjqMNAQhAAAIQgEA8BKJNYOJBRCStJEDQEIAABCDQaQIkMJ0+XjYHAQhAAAIQ6CYBEpjJnCteIQABCEAAAhCYIIFoExj9vIp+5iWUbBNkgWsIQAACEIAABBolMP7i0SYw2oISllCyIQhAAAIQgAAEIBBlAqO3Ln40qkvepoQABCAAAQhMigB+20MgugRGyYreujhC1SXZ3UYJAQi8JrC2ZnZ0ZLa4+NpAAQEIQCANAlElMEpSlKzkoZdd\/Xl92CAAAQh0gwC7gAAExiUQVQIzbtCMgwAEIAABCEAgbQIkMGmfP7uHwOcI0IAABCDQFgIkMG05KeKEAAQgAAEIQOANgagSmGE\/56Kff1H\/m8ipdJAAWypM4PjYbGvL7PKy8FQmQAACEGgzgagSGIFUkqJkJSvZ1Y8gAAEIQAACEIBAdAmMjkTJSlayT1r4hwAEIAABCECgHQSiTGDagY4oIQABCEAAAhAws0YgkMA0gp1FIQABCEAAAhCoQoAEpgo95kIAAhCAQPMEiCBJAiQwSR47m4YABCAAAQi0m0AyCYz\/VlP2uAbZs+NoQwACEBhAADMEINAAgSQSGCUp\/ltNqjtn1fPs3k8JAQhAAAIQgECcBJJIYOJET1QQqIkAbiAAAQgkSIAEJsFDZ8sQgAAEIACBthNIIoHRx0T6uEhSve2HFln8hNMkgbU1s6Mjs8XFJqNgbQhAAAJTJ5BEAuOJi5IX1ctQPjs7M9ft7a11Uc7l\/u7O7qrq\/r7vroqv+wcfHkff2cOXLnJnT938fuJcOdemrgF\/Vql8uG129t\/2JzBTOprt7W3b3Nzsa29vz05PTwtLF9PFxUXheWXWKjNHsQnn9fWNXV1dVdKLFzdyZVV93dy8iuX65rrv7\/z8PFp+ZZjXOSf266vOvdbhC17F7mHwag+vg4OD\/rNKzyw9u\/o3zw5+IYEZ81D39\/ft8PCwr52dHVteXi6spaUlW1hYKDyvzFpl5jx+\/LhPY25uzubn5ytp9t3ZWnwplkePHpn7i5lfGeZ1zon9+qpzr3X4glexexi82sNLzyh\/Xu3u7vbvxXlf2m5LIoHxj4708ZHqfmiqyyap7va8cn193TY2NvpaWVkxPViLSknB7OxsqblF1yo7XnvvzfRsZmamknq9nlxZr4Kv3oOPUHJYdl8pzGvD9RXTOcBrrtC9CF7t4aVnlD+v9OzSvbOLSiKB0cEpQZFUDyWbFNqoQ6A1BI6Pzba2zC4vWxMygULgFQG+QqAagWQSmGqYmA0BCEAAAhCAQEwESGBiOg1igQAEpkaAhbmrk1cAABAASURBVCAAgXYTIIFp9\/kRPQQgAAEIQCBJAiQwSR47m26eABFAAAIQgEAVAiQwVegxFwIQgAAEIACBRgiQwDSCvflFiQACEIAABCDQZgIkMG0+PWKHAAQgAAEIJEqgoQQmUdpsGwIQgAAEIACBWgiQwNSCEScQgAAEIACBKRBgiTcESGDeoKACAQhAAAIQgEBbCJDAtOWkiBMCeQTW1syOjswWF\/N6sUGgbgL4g0A0BEhgojkKAoEABCAAAQhAYFwCJDDjkmIcBCDQPAEigAAEIPCaAAnMaxAUEIAABCAAAQi0hwAJTHvOikibJ0AEEIAABCAQCQESmEgOgjDGI3B2dmZ1abwVIx91fGy2tWV2eRl5oIQHAQhAoF4CJDD18pysN7zb9va2bW5u1qKnT5\/2kyGwQgACEIBA+wgkk8Csrq6alD0i2aSsnXacBL768bfs659+t7I+\/OgTe\/bsWZybJCoIQAACEBhJoEgCM9JZrAOUoJycnJikusepumyS6m6njJfAe1\/5wJbr0PsfxLtJIoMABCAAgZEEkkhgQgpKVsI2dQhAAAIQgMBkCeB9EgSSSWD0hkWaBER8QgACEIAABCAwXQLJJDB68yKRxEz3AmM1CECgeQJEAIEuEkgmgal6eOGv7t7e3losCuOqWndG93d3dldV9\/d9d1V83T\/4eBPHQ10Oq\/h74+thb\/IlxXKOZeMQI+n25ctorsmye2FePPcVzqLdZxE+C3Sf66pIYMY82fDXd\/f29uz09LSwdFFdXFwUnjdorZ\/85Cf26aef1vIrxfrVZO1ROK6vb+zq6qqSXry4kSur6uvm5lUsdfnzfV3fXPfjOz8\/r+08Bp3TJO3Pnz83MVJZ9\/VVX9zFv1emsTa8ip0LvNrD6+Dg4M1zwe\/r\/Rtex76QwIx5oPv7+3Z4eNjXzs6OLS8vF9bS0pItLCwUnjdorZ\/\/\/Of205\/+1Or81WLhmJubs\/n5+UqafXdWrqyqL81\/9OiR1eXP9+X+6jyPQec0SfuTJ09sdnbWFhcXre7ra5Jxx+AbXsXuYfBqDy89o\/x5tbu7278Xd\/FLEgmM\/+yLfv5FdT9I1WWTVHd7Xrm+vm4bGxt9rays9B\/MergWkR6eetgUmTNqrGKt+1eLezM9m5mZqaRer6fQrFfBV+\/BRyg5LOMvby\/yK3+j+LahX3uZe51w1n19tWH\/ZWOcxPdj2VjaMA9ec4Xu+03y0jPKn1d6dule10UlkcDo4JSgSKqHkk0KbdQh0BoCa2tmR0f28AqmNSETKAQgAIE6CCSTwNQBq5wPZkEAAhCAAAQgUDcBEpi6ieIPAhCAAAQgAIHqBEZ4IIEZAYhuCEAAAhCAAATiI0ACE9+ZEBEEIAABCDRPgAgiJ0ACE\/kBER4EhhI4Pjbb2jK7vBw6jE4IQAACXSNAAtO1E2U\/EIBANwiwCwhAYCgBEpiheOiEAAQgAAEIQCBGAiQwMZ4KMUGgeQJEAAEIQCBqAiQwUR8PwUEAAhCAAAQgkEeABCaPCrbmCRABBCAAAQhAYAgBEpghcOiCAAQgAAEIQCBOAiQw+eeCFQIQgAAEIACBiAmQwER8OIQGAQhAAAIQaBeB6UVLAjM91qwEAQhAAAIQgEBNBEhgagKJGwhAAAIQaJ4AEaRDgAQmnbNmp10ksLZmdnRktrjYxd2xJwhAAAIDCZDADERDBwQgAIGiBBgPAQhMiwAJzLRIsw4EIAABCEAAArURSCqBWV1dfQucbNJbHRgg0EIChAwBCEAgFQLJJDB5SYpsJycnJqmeyqGzTwhAAAIQgEDbCSSTwLT9oNoRP1FOncDxsdnWltnl5dSXZkEIQAACTRIggWmSPmtDAAIQgAAEIFCKQKcSmEEE9PGQPiYa1I8dAhCAAAQgAIF2EUgiganjSM7Ozsx1e3trMcj3dX93Z3d16P6+77IWfzX4un\/w8WZfD3UFV0tsD6zkS4rhHKvEIEbS7cuXUVyTVfbC3DjuK5xD+8\/Bn1UqdZ8bQ60ckkwCo7cwOiEvVS+i7e1t29zc7Gtvb89OT08LSxfTxcVF4XmD1pIv7eH6+saurq4q68WLG7mzOvzV5evm5tXe6vLnnK5vrvt7PT8\/r+08Bp3TJO3Pnz83MVJZ9\/U1ybhj8A2vYvcweLWH18HBQf9ZpWeWnl39m10HvySRwOjjI0nn56XqRbS\/v2+Hh4d97ezs2PLycmEtLS3ZwsJC4XmD1nr8+HF\/C3NzczY\/P19Zs+\/O1uavLl\/a26NHj6wuf87J\/dV5HoPOaZL2J0+e2OzsrC0uLlrd19ck447BN7yK3cMmyqvE\/TSGa2hYDE3y0jPKn1e7u7v9+3oXvySRwAw6OCUzeiMjqT5onOzr6+u2sbHR18rKiunBWlR6eOphU3TesPGKrTfTs5mZmcrq9XpyZ70a\/PVq8CUfoRRcHbGJlfzK3zC2benTXuZeJ7B1X19tYVAmzkl8P5aJoy1z4DVX6L7fJC89o\/x5pWeX7nVdVFIJTF6SIpvUxcNlTxCAwFgEGAQBCLSQQFIJTAvPh5AhAAEIQAACEMghQAKTAwUTBKZKgMUgAAEIQKAwARKYwsiYAAEIQAACEIBA0wRIYJo+gebXJ4I2E1hbMzs6MltcbPMuiB0CEIBAYQIkMIWRMQECEIAABCAAgaYJNJ\/ANE2A9SEAAQhAAAIQaB0BEpjWHRkB10lAf120LtUZF74gAAEIjCKQej8JTOpXQOL715\/Z1p\/brkNPnz7t\/\/+yEkfK9iEAAQhMhQAJzFQws0isBL768bfs659+t7I+\/OgTe\/bs2fS3eXxstrVldnk5\/bVZMXECbB8CzRIggWmWP6s3TOC9r3xgy3Xo\/Q8a3gnLQwACEEiLAAlMWufNbiHQGQJsBAIQSJsACUza58\/uIQABCEAAAq0kQALTymMj6OYJEAEEIAABCDRJgASmSfqsDQEIQAACEIBAKQIkMKWwNT+JCCAAAQhAAAIpEyCBSfn02TsEIAABCECgpQRKJjAt3S1hQwACEIAABCDQCQLJJDCrq6smZU9NNilrpw0BCEAAAhConQAOayOQRAKjBOXk5MQk1Z2e6rJJqrudEgIQgAAEIACBuAkkkcDEfQREB4EKBNbWzI6OzBYXKzhhakIE2CoEOkMgiQRGb1g6c2JsBAIQgAAEIAABSyKB4ZwhAIFICBAGBCAAgZoIJJXA6Odcyr6NOTs7M9ft7a3FIL8G7u\/u7K4O3d\/3XdbirwZf9w8+3uzroa7gaolNrGr2p9ikGK4LYojj+5Nz4Byaugb8WaVS96WuKpkEpkryosPf3t62zc3Nvvb29uz09LSwdDFdXFwUnjdoLflSbNfXN3Z1dVVZL17cyJ3V4a8uXzc3r\/ZWk783jOr2d31z3Wd3fn5e2\/kOOvdB9rqvr0HrdMUOr2L3MHi1h9fBwUH\/WaVnlp5d\/ZtTB78kkcBUTV507vv7+3Z4eNjXzs6OLS8vF9bS0pItLCwUnjdorcePHys0m5ubs\/n5+cqafXe2Nn91+dLeHj16ZHX5c06T8lfn+Q4698\/Z\/+7v7J\/84R\/a8he\/aHVfX59bp8T1Hvt8eBW7h8GrPbz0jPLn1e7ubv++3sUvSSQwOjglMS61JX2c5DbVZRuk9fV129jY6GtlZaWfNOjhWkTzD0nG7OxsqbmD1lG8vZmezczMVFav15M769Xgr1eDL\/kIpeDqiE2s5HcS\/gad0yTt2svcw7Wl5Kzu62uScTftG15zhe5F8GoPLz2j\/HmlZ5fudV1UEgmMkpNQ4UG6PbRRh0BZAnrNXofKrs88CEAAAl0kkLenJBKYvI1jg8AkCOjzZn3uXFVPnz7t\/9D4JGLEJwQgAIEuECCB6cIpsodoCHz142\/Z1z\/9biV9+NEn9uzZs2j2RCAQgAAEYiRAAhPjqRBTawm895UPbLmq3v+gtfsncAhAAALTIkACMy3SrAMBCECgJAGmQQACbxMggXmbCRYIQAACEIAABCInQAIT+QERHgSaJ0AEEIAABOIjQAIT35kQEQQgAAEIQAACIwiQwIwARHfzBIgAAhCAAAQgkCVAApMlQhsCbSKwtmZ2dGS2uNimqIkVAhCAQGUCJDAjETIAAhCAAAQgAIHYCJDATPlELi4u+n9hlT83P2XwLVyu6DWia0vKm9fC7RMyBCDQdgITjp8EZsKAQ\/d6uHz729+2r33ta1b1T81rvv5sfeifercI6Hx1zuNK19XHH3+ce33xvybo1rXBbiAAATMSmCleBUpgfvrTn1odf25ef65ef3J+iuGz1JQJFL1OfvMPvmO\/\/vt\/bB99408+978y0HXC\/5pgyofHcjEQIIaOEyCBaeCAa\/lz8\/pz9fzJ+QZOb3pLjnOd\/NN35m33B5\/Z+wtfsvfe\/xVb\/PKaLT+Un\/vfGbzP\/5pgeqfGShCAwLQIkMBMizTrQAACaRFgtxCAwEQJkMBMFC\/OIQABCEAAAhCYBAESmElQxScEmidABBCAAAQ6TYAEptPHy+YgAAEIQAAC3SSQfAKzurpqUjePt8FdsXR0BPL+PkxZW3SbCwIad0\/6rUBp3PF1jQtCpQoBCFQgkHQCo8Tl5OTEJNUrcGTqBAj87O\/\/1v77f\/6B\/ezvLybgvXsufzaCV9G\/KzPs78\/E+ndllGR885vfHOvvLA37uznD9l61L1Z2o74jlOx973vfM5WjxtJvfU7wmuyV0NUEZrLU8D4VAj97SFz+x3\/5wVTW6sIio3gV\/bsy+ltDefK\/K6NkoQ7VyV7x6G\/ejLNX7UNrDxs7zpg8RoNs8qf4FGcdUvzTkhKX73\/\/+9NarvXrwGvyR0gCM3nGrFCSQK\/X68\/8whe5TPsgRnwZxWucvyvzub8fo781lKfXf1emrjc6v\/Xbv9v\/32uM2F6h7rH2+v6rv48zdOw4Y\/IYDbK99lcnux\/\/+Md9fnUkRMN8+AEMGzPpPo8hxjK7d48xax+37fOnX7ZnRZ4MY57VuBfdsHG+1M\/+z4X934e3C1UVs786Ygt9hPWq3DQ\/Zn9FYvv\/L39utw8atqci\/uRnlNyf3ibo7UUVycdf\/9Vf1PYA9tjG+R4bZ+w4Y0bxCvvdn\/ZdhZvmyofY1ZUMjfpoTOsofpWjxk6qXx+\/TSthG3Yvz+vLfnQpTlV41bVXxdBVkcCMONkvfelLtr6+broYq35TyoeW+9Fn\/9J++G+eVpb8xOqvjthCH2Eddr+4dv79n37D\/t3\/\/p\/2H\/70UxvEaJC9LEf399\/+0\/fsv\/7Hf1tJ8qFrWN8bVb+\/NF9+5E8xjtqfxowaO86YUeuE\/e5P+66LnfbQJQ3biz5+0xnrrGOTYhsWe9E++atjr\/KhZ5ieZUVjiH08CcyIE9Kh7+\/v2+HhIYJBdNfAZz\/8of3zP\/uz6OLi+4X7BddAPNeAnmEjHnWt7CaBGePYlMRsbGwYggHXQNevAfbHNd69a0DPsDEeda0bknQC478+rV+hVr11p0fAEIB3TfGSAAAGeElEQVQABCAAgUQJJJ3A6MyVuEiqIwg0TYD1IQABCEBgPALJJzDjYWIUBCAAAQhAAAIxESCBmfJp6OMqacrLjrlc88PEJlQYkdtDW6p1scjuXTZpXHt2XJfbWS5qhwr37vbQllJ90P6L2lNhlsfFbV6GLPJsYT\/18QmQwIzPqvJIXbj6uEpSvbLDjjoQH5dvUbzcprrbUyzz9i9bHp9B9pS4iUHefp2XSu\/XWLUl1d2eSqk9a++S6r5v1WWTVB9l9\/6ul2IhJpLq4X5lc7ldY9ymutspyxGIKoEptwVmQSAtAroBprXjaruFVzV+zIZArARIYGI9mYTj0n+ZSAkjYOtTIKBrTJrCUq1ZgmSv2FEN46VrSyrmsfToJCeSwCR57HFvWjcFiW\/+uM+p7dHpGpO4ztp+knHGr2tL4vqa3PmQwEyOLZ5LENA3fIlpTIFAIQJcZ8Nx6aFbiNFwd53vzfKC3XSOnARmOpxZZUwCuhGMOZRhEChNgOtsMDqx4QE8mE+2J4+XbNlxtOsnQAJTP1M8QgAC0yXAajUR0IOX5GV8mPAan9UkRpLATILqAJ+6MeiCl1QfMCxps7iIj6S6w1BdNkl1t1O+IiAmYiOp\/spqprpskupuT70UCzGRVHceqssmqe72lErt3eX7Fgu3qT7K7v0plM5Fpe9XjNSWVB9l937KYgRIYIrxqjxaF7NU2VGHHYiPlN2ibFLW3ni7gQDyOMgmZcORTcraU2rn7V82KctBNilrT6GtfYcK9+z20Kb6ILv6ui7fu5fhfvNs6h9kVx8qRoAEphgvRkMAAhCAAAQgEAEBEpgIDqFiCEyHAAQgAAEIJEeABCa5I2fDEIAABCAAgfYTqJ7AtJ8BO4AABFpCQD8U2ZJQJxYmDCaGFsctI0AC07IDI9x2ENBDJiuPXHav55XerzJU3ljZwjFhXX1SaPO67IOkMYP66rZPaq1J+a17\/\/hLmwC7r0aABKYaP2ZD4C0Cenj6bxqEpew+OKy7TWVo11zZvFR9kDQmK42Vv6xdbdnVP21VWVdzFfu0Yy6znmItM2+cOWIwSf\/jxMAYCMRAgAQmhlMgBghAAAJTJ8CCEGg3ARKYdp8f0UdIwP8LOftfybJ7uKpn+9WW3cfUUcqf\/EqhP9nD9qC65oXycbKprtKltiu0qS57WHpddkltl9rjyud4mZ3ndpXep3qo0K6694X10Ca75DYvZZPU9tLrYVs2STbJ6yol2STVXWojCEDg8wRIYD7PgxYEaiGgBEGa1gPI1\/Ey3ITikPL6wnHZusZrXijZfJzqeX2h3euao7Feqq665GNkk9SWfZQ0TuNDyebzVM\/rC22qa1zeHNnUH8rHqgztqsvmc7yUXXX1qR5KNvVJqntfti27+mVHEIDALwiQwPyCBTUI1E5ADx9p0g8grREqbyPeXyQWjQ0V+pW\/sO112X2O6m4fVI4zZtDcrD30Fdaz4zw+lWFf3hyNcYVjs\/W8ueEY9+Fl2Jedq7bG+Ri1vU4JAQi8IkAC84oDX5MjMLkNhw8eX0UPoKw9tKlPbR9fVym\/WV9aJ8+eHae2xmYl+zDJt88ZNq6pvjA+xTksjiJjh\/lRn9bKSvZB0litLw0agx0CKRMggUn59Nk7BAoSGPdhqnGugksMHO4P9IEDHjq05kPRyL9F1x423vu0Z8nb2pjqsqmOIJAyARKYhk6fZbtLQA8XPWSykj27a9k0TmW2T3bZwlL1UOqXQpvXZZdfb4el7OofJo0J56gu27A53qdxLs0L7WpLbitbyr\/8hJJtlD+NCecMGz9obNYuf7K5L9Vlk2QL27JJsqkvT+rTGJfaeeOwQSBlAiQwKZ8+e58YAT1wsvLFZPe6ykFt2UfJ5+eNU580rE\/9WWm821QPFdq97qXGqa7SH7wq1Zbdpbaktpequ\/JsYZ98hm2Nd4V2r3upMWFdbZfsqqvMSvZQ3h\/aVHe7l7JJ2bZsUmj3elhqjMvt2rts3qaEQIIE3myZBOYNCioQgEBdBPSQddXl0\/3Ir9dTK1Pee2pnzX5HEyCBGc2IERCAAAQgAIFXBPgaDQESmGiOgkAgAAEIQAACEBiXAAnMuKQYBwEIQKB5AkQAAQi8JkAC8xoEBQQgAAEIQAAC7SFAAtOesyJSCDRPgAggAAEIREKABCaSgyAMCEAAAhCAAATGJ0ACMz4rRjZPgAggAAEIQAACfQL\/CAAA\/\/+lDmusAAAABklEQVQDAMXBrMz3\/PRTAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:07e238a9]
%   data: {"dataType":"text","outputData":{"text":"[16:34:19][INFO]  AUGMENT_FACTOR=1: augmentation disabled (corpus = 500 unique SMILES)\n","truncated":false}}
%---
%[output:8ed044e2]
%   data: {"dataType":"text","outputData":{"text":"[16:34:19][INFO]  --- R05 | Section 2: Character Vocabulary  [Research L4] ---\n","truncated":false}}
%---
%[output:51c74b06]
%   data: {"dataType":"text","outputData":{"text":"[16:34:19][WARN]  The vocabulary contains unexpected characters: [K] -- the generation quality may drop.\n","truncated":false}}
%---
%[output:4b690a48]
%   data: {"dataType":"text","outputData":{"text":"[16:34:20][INFO]  Vocabulary size: 37 characters\n","truncated":false}}
%---
%[output:15cec398]
%   data: {"dataType":"text","outputData":{"text":"[16:34:20][INFO]  Special tokens: PAD=1  START=2  END=3\n","truncated":false}}
%---
%[output:494254ba]
%   data: {"dataType":"text","outputData":{"text":"[16:34:20][INFO]  --- R05 | Section 3: Bigram Markov Chain -- A Simple Generative Baseline  [Research L4] ---\n","truncated":false}}
%---
%[output:2813894b]
%   data: {"dataType":"text","outputData":{"text":"[16:34:20][INFO]  Markov model built: 37x37 transition table (from 500 SMILES, 23229 bigrams)\n","truncated":false}}
%---
%[output:2015cf0c]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeydC5BkSVnvs2dqH+w0u70s49g70\/JcLnABeckMgYyLeBVRMGBC1AF8gHDRqw6iKBKEIhKCrFxjQfCBoIKuPBwFUeAaPASEAEVZAUFBFpGGZmiWbna7d2vcmp2b\/5rK2ewzp6rOI7PqnDy\/jfomX19+mfnL6nP+lae6d9dp\/oMABCAAAQhAAAItI7DL8B8EIAABCEAAAiUJ4D5vAgiYee8A40MAAhCAAAQgUJoAAqY0MjpAAAIQmD8BZgCBrhNAwHT9HcD6IQABCEAAAi0kgIBp4aYxZQjMnwAzgAAEIDBfAgiY+fJndAhAAAIQgAAEKhBAwFSARpf5E2AGEIAABCDQbQIImG7vP6uHAAQgAAEItJIAAqbSttEJAhCAAAQgAIF5EkDAzJM+Y0MAAjsI3PWud91RptA8AuxR8\/akVTMKOFkETECYTQ2lC06e+fNVu1\/uUn7a2qe1z4tV2XlN8vfbxuXz1un75rU3vW7c\/FXvrMoa1LdKP\/pAAALFCSBgirNqted1111nstbEi+y85zTv8Zv8JovNRvH1HvUZqM4vh8orriwvnuo1D2cq5\/k1uS7mnMUlZvzIXAmfEAEETEKbWWcpuijV6d\/mvtPWPq29zWt3cx+3xnH10\/q59qamWpcsOz\/dmLP12XK2D2UIQGA+BBAw8+HeuFF14XaTUl6mcl7q1ynvTP4ylV3q8nll1fnmfJXK1Oan2bzKMvnJXF6pM9U7c3VKXZ1SV\/ZTl\/fbXV5tzlQnU9mlystUzjO1+eZ8VKe8UpnyMuV9U52zvHq\/Tnnnq1RlZyo7U53L+6mr91OXl182r7IztTtzdUpd3bTU+SqVOX\/lfZtW79rLpHnx8\/r7fspnfVTnbNhm\/3Fll9qq4UtlZZTK\/LzKMtU5U9k3v15516a8zJVdqjqZyi51eb\/s16keg0BTCCBgmrITkeehi1DW8j5Zykf1Mpd3U3NltalOqW9qV71MedemvMwvyydraledUpnyMr+vymrzTe2qlymf1zauXn2cqZ\/ySmXK+5aNIR\/VOR\/lVedMZdeWTZ2PUt9PedXJ1Mcvq06mOrXJVHbm6l3Zpa5+nL\/qp5liyUepTHnfNIbqfVOdfJTm1attkqmP2pXKlM\/GUr3q1CZT2Zlfr7aipn4uhlKV8\/qqXu2+qc75Kp\/X5tcpL7+8PqpTu2\/OV6lfr7zqXB+Xql55tSnvm+rUJlPetWXLqle76jEINIkAAqZJuxFxLroIZS3voiQf1cuU96eULatNfs5Udpb1zZadX5E0r68bU6kfI89X7ar3fVVWfUgLETNEDK1Ja3Wm8siiJm48l7rBtCbV+WWXb2Kq+Vadl9\/Xz2fjiYczvy2vj\/NT6vtm83l9fR\/1981vy\/ZVWb7OR2WXJ4VAUwggYJqyEw2Zhy5auljJpk3J9y3iPy1e0faq42qO6isrOlYb\/bQ+rdXZrNbgxvNTN7bqNC+Zq+tqKgbi4WwShzK+k+KozY3np6ofZ\/LT+LJxPtRDYJ4EEDDzpN\/QsXXBchZ0inMMpvVoeF2UZa6sOiwOAcfYpeIuc+XsqJPasr6xynXnMG5tsebrxy079iR\/1yYeMlfWeMqrTnkMAvMkgICZJ\/0Zjq2LTtbGXYRU70x9xk1TPmp3Ns6vTL0fc1w\/30djj\/Pz67N9VPbbXV71iilzdS7129QuU51rL5Oqr7NJMdTm\/FyqOjeWq1Pq6pWq7Mz5KnV1SuWnuqImf\/WTZfv4bWqXqU5+SlV2prLqi5h8XT\/5+2VXrzq1yVydUr9ebUVN\/dTfmcp5fVXvfFyqujxfv04+zl+p35bNj\/PN1iuO6lx\/5VUnU51fVp1MdWrLM7XJx5nKeX7UQWCeBLokYObJea5j6+KTZ\/6k1K6yUnfRUqqyq1eaNbX7pnaVlTqbVnZ+LpW\/TGWXKu+b6n1Tm8pKffPrlHc2zkf1WR+VVS9T3jfVyVSn1Le8OteuNmd+ncv7qfNzqWtzZZe6eqWuzqXj6lQvk59S2bi8axvXrnrf5O9sXL1rd6n89L5zZaWqkykvU9431TkbV+\/as6n8s3Uqq96ZyuPM+bjU+ans8i7165T3TT4qK82a6n1z7X6d8q7epaqTZcuqk\/n1Lu+n8nHm6rU3qnNlUgjMkwACZp70Gzq2LlDOGjpFppUwAb33El5eq5fG3rR6+2pMvpldETDN3BdmlTABbgJxNheucbgSFQJNJYCAaerOMC8IQAACEBgS4B8I5BFAwFgqq6urBoMB7wHeA7wHeA\/YW0KpV+j3TKnBO+7ceQGjN9\/\/fshDzOHDhzEY8B7gPZDzHuDa0KXr4+WXXz78QFtEG+j+8exnPzvoe+aHfuiHxo6vL1E7y5vfpLY8\/7bXIWDs6cunLrzQPGN93TxvbW2qHdnYGO55UX\/FvMDGLWq9Ufzz7XyK9pHfaTtGIRvFP23jF\/IfxV23aVG7YTTGhh2jaJ8TNn5R2xzFv97GL9pHfo+2YxSxB4ziH7bxi\/g7n\/9p4xe1A6Mx7m7HKNpHayhqVRnFjl\/4PTfiU\/Z9+nW7B0XtptEYN9o9KNrnqzZ+UbtxFH\/Txi\/aR3432DGK2M2j+Ns2fhF\/51P0Z1J+VX6Wd9v5F7VdozXssmso2kd+sd6n+rm50N4Phhf5Av9IwHz4wx82V131YnPNNa+rbceO\/bRRvLyhJU70PS9nKvt+Ko9r8\/1SyndewLjNvFe\/b+5dwOSnPkqL+Mtnl41b1HZbX8Uv6u\/8Ttt+RcxYP8Uv4uv7nLT9ypjG6JfoI9+ipnm4+EX7yG\/ZzqeoKX5RX+d3sY1f1C6xvhqjiL\/z0RqKWlVGseP776lJ+arv01ss1zKmPRiU6PPf1reouT1QWrSP\/DSfIqZ1av5Ki\/g7H82njGkMvS+K9lmwjMqY4pfxl6\/mU8Q0Z8Uv4isf568+ZezgwQeZQ4fqm+KUGbfrvskKGKlRZyE3ee9gYHQKozRkXBdrwcbXKYxSVxcyPW3jn9anHpuGjOvHGtjY+uR2yqZ+fai84uuTktJQMf04t7fz1inMok39+pD5C2xsncIoDRnXxRKbmIxix5\/F+\/RWuwc6hYn1PlVcncIodfsSMtX8dQqjNGRcP5b2OebPsrF7oFOYWNc7zT\/mz8FtrE7Z7CCAKY4NU+Gl05cY97wKU5lZlyQFjDZRm+lM5VBEJVyObG6GCndOHP0gn7e5eU59sAp7wTi9uVkiXHlXXbBv2Nws37FgD12Uvr65WdC7vJuEywM3N8t3LNFDwmVlc7NEj3KusRnFjq8b2yzepzdtbpYDW8JbPwc3bm6W6FHOVcLl5s3Ncp1KemsNMX+Wdb3btblZclbF3aO\/T89Opb54WV39LxutuoCxnY275ynfBUtOwEisaBP9zVNZ9X4deQhAAAIQgEAYAhIe9UTM8eNvMUePPr3ydLp4j2u8gKm8m5mOEjGZKooQgAAEIACBAATqiRdjBubIkUeZY8eeOnYuuodJpDhT2TmrTmWlMuVdW8ppZwTMtE1c7\/WMbJof7RCAAAQgkBaBnr3+y+a5qgMHls3Bgw+YOAUJE2e+o+pUVipT3hiTfLIr+RWOFihVOsrmJi9cXjbHVlbM8aWl3HYqIQABCEAgTQJ7FhfNfnv932fvA9VWWP8Rkk5hjFGcajPoYq\/OCJhpm+v+rsvhra1prrRDAAIQgMA0Ai1q37bXff1tGf3GUrVp13+EZOxjJIOAKYU\/OQGj47PsaYvKqp9Exv1dF\/2W0SQ\/2iAAAQhAIC0C+m2lOn8H5ozwCCFiOIEp885KTsBo8RIrEi3OVFY9BgEIdIYAC4XADAmEEC+KgYAps2lJChgBkGhxpjIGAQhAAAIQiENAwkMCpK4pTpwZphg1WQGT4maxphYRYKoQgECHCNQVLq4\/AqbMmwYBU4YWvhCAAAQgAIFzCEh4OBFSJ1Wcc4JTMYYAAmYMmJZXM30IQAACEJgZgTqixe+LgCmzZQiYMrTwhQAEIAABCJxDQMLDFyJV84pzTnAqxhCII2DGDNbkav1vtD5rJxjD\/s3GjW1fsGPEtIts\/Jhmw0d\/XWxHiGn6E4gxba+df2zbbceIaQ+z8WPanW38mHahjR\/b9tgxYppukTFNN5XYZhE17FVVsGT7aWcatrQGT0fvswZPj6lBAAIQgAAEmk5AwiMrRqqUT5mmr7RJ80PANGk3mAsEIAABCLSQQBWxktdHQqiFy5\/TlJMUMPoDdlmeeXVZH8oQgAAEuk2A1VcjIOGRJ0jK1ilOtRl0sVeSAkYbiWARBQwCEIAABOITKCtUxvkjYMrsVbICpgwEfCEAgWYQYBYQgAAEihJIVsDofyPAKUzRtwF+EIAABCBQnYBOTsadqpSpV5zqs+haz2QFTNmN3Oj1zKa1sv3wT4kAa4EABLpIoGev\/bLqay8jUib5ImDK7MGuMs5t8y1zCvOa5WXz0pUV8+6lpbYtk\/lCAAIQgEANAnsWF81+e\/3fZ+8D1cJIeEwSJkXbFKfaDLrYK2kBow0tKmIev75unrK2Zh64taVuczEGhQAEIACB2RPYttf9E\/b6v7mxUXHwogJlmh8CpswGJC9gisK4S79vZEsDvcGK9sIPAhCAAATaTmBgr\/t9ew84aa3aWiQ8dO+oa4pTbQZd7OUJmHSXr1OYdFfHyiAAAQhAYL4E6goX1x8BU2YfkxQweYIlr64MKHwhAAEIQAACuQSMhIcTIXVSxckfgdpzCSQpYM5dJjUQgAAEIACBWATqiBa\/72QBoz8N4ixvJZPa8vzbXoeAafsOMn8IQKDrBFj\/3AlIePhCpGpecfIXI3GiJwnOVPY9VR7X5vullEfApLSbrAUCEIAABOZAoKpgyfYbL2DmsKjGD4mAafwWMUEINJwA04NA5wlIeGTFSJWy4lSDqdMXncLIlK8WpV29EDCj\/fqQTf8uktmwrX\/daFcQ02z46K9n2hFi2is+Z0xMW7fzj23n2TFi2pts\/Jj2bzZ+TIv5M+Bix95jiyjqa9NGj212iIa9JDzq2erq1+2abrVW7eWEi8SL8tWitKsXAqZd+8VszyVADQQgAIE5E5B4qXLicluf48c\/bY4e\/X9zXke7hkfAtGu\/mC0EIAABCCRI4MiRu5ljx+47dmXuZEWnKzKVnbMrK5X5bc4nxTRZAaNNdBZ14wgOAQhAAAIdJ3DbSYox1fIHDlxgDh6840SOEibOfEfVqaxUpnwXLEkBI+GiTXSmchc2kzVCAAIQgMA8CNR\/hHRG+CjOPOY\/nzHrjpqcgJFYkXDxwaiser+OPAQgAAEIQCAMgWqnLmdEi98XAVNmP5ITMGUWjy8EIAABCHSVQMh1S3j4QqRqXnFCzivtWAiY0f7e3OuZvrVRkQQCEIAABDpCoGev\/bLqy60qWLL9EDBl9gABM6L1z8vL5gMrK+a6paVRDQkEIACBeASI3BwCexYXzX57\/d9n7wPVZiXhkRUjVcqKU20GXeyFgBnty7r9gQAAEABJREFU+r3X180D19bM5VtboxoSCEAAAhDoAoFte90\/Ya\/\/mxsbFZdbRazk9UHAlNmA5ARM3hd29QVe1U8Cc2m\/b2QXDvSmmuRJGwRSIMAaIAABR2Bgr\/t9ew84ac3VlUslPHTvqGuKU27kLnsnJ2C0mRIrEi3OVFY9BgEIQAACEAhPoK5wcf0RMGX2JkkBIwASLc5UxppFgNlAAAIQSIeAhIcTIXVSxUmHSuyVJCtgYoMjPgQgAAEIQOAMgTqixe+LgDnDs9i\/HRUwxeDgBQEIQAACEJhOQMLDFyJV84ozfTQ8zhBAwJzhwL8QgAAEIACBigSqCpZsvxYImIqEYnRDwMSgSkwIQAACEOgQAQmPrBipUlacDmGruVQETE2AdIcABCAAgZkRYCAInCWAgBmhuNim+hu8McyGbv3rPLuCmGbDR3+derQxMe3+dzEmpu23hGJb344R05Zs\/DabnX70lz6Dx7TYC7ifHSC22SEa9qpy2pLXRzvfsKU1eDoImAZvDlODAAQaRoDpQCCXgIRHniApW6c4uQNQmUMgWQHj\/oidS3PWThUEIAABCEAgAIGyQmWcPwKmzGYkKWAkWtwfsXOp6sqAwRcCDSTAlCAAgUYSkPAYJ0rK1CtOIxfYyEklKWDySEvI5NVTBwEIQAACEKhHoIxImeSLgCmzD0kKGIkVTlzKvA0K+uIGAQhAAAI5BCQ8JgmTom2KkxOeqlwCSQoYrdSJGAkZmeowCEAAAhCAQHgCRQXKND8ETJm9aZOAKbOuoa9EjLNpIma71zM3WRt25B8IQAACEOgMgZ699suqL1jCY5o4KdKuONVn0bWeSQqYaWIlb5Pft7xs3r6yYj65tJTXTB0EIAABCCRKYM\/iotlvr\/\/77H2g2hKLiJMiPpMFjO5tzrLzdPUu3dmeZilJAVNlqx68vm4Or62ZO29tVelOHwhAAAIQaCmBbXvdP2Gv\/5sbGxVXIOFRRKBM81Gc\/ClImLgnCkpV9j1V58yvTzmfpIDRJmpzfVPdpI3c2+8b2UUDvcEmedIGAQhAAAJlCDTdd2Cv+317Dzhprdpcdd8IYeMFTNF56b437X5XNFbT\/ZIUMIKuDfRNdRgEIAABCEAgPAEJj2YImPBra27EZAVMc5EzMwhAYLYEGA0CsQnUFy+rq7faSUoI2YRXIQIImEKYcIIABCAAAQjEI3D8+Pnm6NHb1xqgS4+PBAoBIwoYBCISIDQEIJA6AZ2c1DuFOXLkZnPs2PZYUPpKhASKM5Wds+pcvkspAqZLu81aIQABCEAgAoF64sWYgTlw4KQ5eLA\/cW4SLc58R9Wp7FLlu2AImOR3mQVCAAIQgEBcAvVPYCRijFGcuDNNKToCZrSbr7PpKyOZDdv61y12BTHNho\/+2v02Y2LatadvNjHti5ZQbLNDRH1db6O32ez0eU0h8C7bHtvsEA171T+BMfYUxiBgSu1rdAFTajY4QwACEIAABNpGwP0CkQ5Q6pjitG3tc5xvsgJGX2rK2hw5MzQEIAABCKRKQMIjhJ3eAYjCFALJChitW19o8k11GAQgAAEIQCAogTqnLtm+QSeWdrCkBUzaW8fqIAABCEQkQOjiBHT6khUiVcqKU3zUznsiYDr\/FgAABCAAAQjUIiDhEcJ4hFRqG5IWMP53YEpRwRkCEJg3AcaHQHsIVDltGdenPaue+0yTFjBlvv+yu9czsrnvCBOAAAQgAIGZEujZ67+s8qA6fRknSMrUK07lSXSvY9ICpsx2Xrq8bO64smL2LC2V6YZvqgRYFwQg0BkCexYXzX57\/d9n7wOVFi3hEcJ4hFQKPwJmhOuG9XWzsbZm+ltboxoSCEAAAhDoAoFte90\/Ya\/\/mxsb1ZZb5pRlmm+1GXSyFwJmtO3\/3e8b2amB\/qLiqHJ+CSNDAAIQgMCMCAzsdb9v7wEnrVUaUqcv04RJkXbFqTSBbnZKVsDo+y\/d3FJWDQEIQAACEEifQL6ASX\/drBACEIAABCAQhoBOTkIY34EptR8ImFK4cIYABCAAAQhkCHiPh0zdfCY0xfEEEDDj2dACAQhAAAIQmE5Apy91hYv6K8700fAYEUDAjECQQAACEGg\/AVYwFwISHiGMR0iltq\/xAkZ\/TbfUinCGAAQgAAEIzJKATk9C2Szn3fKxGi9gZsX3k5bEdiQ7ZBcR255mx4hp59n4Me0yGz+22SGivnYv3M7EtKiTHwWvu8fT+o+GIZlA4KO2LabZ8FFfe2z02GaHaNYrxOmLYnACU2pf7S27lP\/MnfXr0JzCzBw7A0IAAhCAQFECEh8hTmAUp+iY+JnGCxgnXpT6xt5B4FwC1EAAAhCYA4EQ4sXFmMP02zpk4wWMTmDyrAxwCZ8y\/vhCAAIQgAAEChPQyUkI4xFSYeRybLyA0SQlQGQur7SJxpwgAAEIQKCDBCRe3AlKnVRxJuDTfdBZnptrU5rXnlpd4wWMNkInMA688qpz5WmpfNVnmh\/tEIAABCAAgUoE6oiWbN8xE3D3Mt3PZCr7riqr3pnf1oJ8pSk2XsBUWhWdIAABCEAAArMioJOTEFbzEZJEjGxWy573OAiY0Q6s9npGNiqSQAACEIBARwj07PW\/Z63yciVesicpVcqKU3kSxrjTl66IGATM6M1ydN+yObx\/xVx9ydKohgQCEIAABLpAYM\/iotm\/smL2LS\/PbbmrX+3Nbey2Dtx4ASNF6dSkUpnqQgO\/6vp1c82JNXNkeyt0aOJBAAIQmESAtjkT2N7aMifW1szmxka1mVQ5bcn0Of6+RXP0RfMTUNUWPt9ejRcwwiPB4pvqipr6SfRM8z\/Y75tD1g4MBtNcaYcABCAAgYQIDOx1v2+v\/yetVVqWHv3UtCMP3TLHHjteQLl7me5nMpXdXF1Zqcxvcz4ppo0XMNqMLPi8uqwPZQhAoCAB3CAAgXoEJF4yJyqmZPnApQNz8Ir+xHlImDjzHVWnslKZ8l2wxguYEJugDUX0hCBJDAhAAAIQOIdASbEyUdycE5yKcQQaK2AkOGSauFLfJEhUX8aq9CkTH9\/KBOgIAQhAoN0EdAITwmr+GnW7IZaffWMFjASHTEtS6pvqMAhAAAIQgEAjCEi8hDiFUZxGLKgdk2isgHH4JFxcPkpKUAhAAAIQgEAdAiHEi4tRZx4d69t4AaP90OMjpTI\/rzIGAQhAAAIQmCsBnZyEsJY9Qporczt44wWMBIt\/CqO86uzcg74+ZN98fxfJ9KfxYtsXLI2YZtGYmLZp5x\/bHmbHiGk2fOtft9gVxDQbntcUAo+17THNho\/6eriNHtvsEM166eLoTlDqpIrTrJU1ejaNFzCNpsfkIAABCEBgTgQaNGwd0ZLt26BlNX0qCJim7xDzgwAEIACBZhPQyUkI4xFSqX3uhICJ8cipFGWcIQCB5AiwIAicJSDxkj1JqVJWnLNByUwj0HgB477zIhHiTHXTFkY7BCAAAQhAYCYEqoiVcX1mMuE0Bmm8gBFmCRbfVFfG1Ffip0wffCHQbALMDgIQaAwBnZyEMB4hldrSVggYiY+slVolzhCAAAQgAAEIJEWg8QJGwkUnKKKuVKZ8aPtqr2dkoeOmGo91QQACEEiFQM9e\/2WV16PTl3GPhMrUK07lSXSvY+MFzKy25CXLy+YXVlbMW5aWZjUk40AAAhCAQAMI7FlcNPvt9X+fvQ9Umk4ZkTLNt9IEutmppQIm\/GY9dX3d\/MLamnnY1lb44ESEAAQgAIHGEti21\/0T9vq\/ubFRbY46OQlhfAemFP\/WCBg9OtLjJJnyZVZZpM\/\/6PfNPa3dcTAoExpfCEAAAhBoOYGBve737fX\/pLVKS5F4mXayUqRdcSpNoESnhFwbL2B8saK8LCH+LAUCEIAABNpOoIg4KerTdhYznH\/jBYxOT+rwUH9ETx2C9IUABCAQjECagXRyEsJ4hFTq\/dF4AVNqNTnOiJccKFRBAAIQgEA4AhIvRU9YJvkpTrhZJR+p8QJGAkSnKMnvBAuEAATiE2AECMQgMEmUlG2LMb9EYzZewDjxotS3RPeDZUEAAhCAQNsI6OQkhPEIqdTON17A6AQmz0qtEmcINIMAs4AABFIkIPFS9qQlz19xUuQTaU2NFzBat3\/y4vKqD2lPtMEeGcneYeO23fJ+1tpW9wG7DzHNhucFgdoEvmAjxDQbPuprFte6U6dPmxj2rve8pxobCY9QNmEG7v6nNOumOt+y7SmWGy9gtCE6gRF8pTLlsQoE6AIBCEAAAuEJhPo0JxE0ZnbuXqh7oEzlrKvqnWXbUiw3XsCkCJ01QQACEIBAQgQkPEKIGMWpgUWiRlYjRKu6zlLAtAoMk4UABCAAAQi0iYA7femKiGmNgNHGaFNkyrfpTcVcIQABCEAgYQI6Oalpqzf2jFGMXEzTK7t4X2y8gPE3RXnZ9K28zUOC57YSOQhAAAIQgEBgAgEeHx2\/btEcfc9y5Yl18V7XeAGj3dTGZE31GAQgAAEIxCfACFMI6OSkpog5srJljt1zY+xA+vDu3wdVds6qV1mpTHnXlnLaeAHjNkMb4tu0TVE\/mfyUypQfZ71ez8jGtVMPAQhAAAJpElhdXTWyyquTgKlpBy4cmIOX9SdOYdw9UPXqqFSmfBes8QKm6iZoE2Xqr1Sm\/Djbt7xs9q+smEuWlsa5UA8BCMyFAINCIC6B48ePm8OHD5ujR49WG6jm6Ytx\/SWCqs2gk72SFTBld\/P69XVzYm3NbG9tle2KPwQgAAEItJjAkSNHzDXXXGOOHTtmKv0n4eFESJ1UcSpNoJudGi9gdHIy7fHPpK1T\/0ntrq3f7xvZYDBwVaQQGBLgHwhAIG0CBw4cMIcOHTIHDx40lf6T8AhllSbQzU6NFDASLL5pa\/yy8qrDIAABCEAAAnMnUOfUxe8rETT3xbRnAo0UMDo1mWbtQVx3pvSHAAQgAIFGE5Dw8IVI1bziNHqhzZpcIwVMFpF\/4uLns36UIQABCEAAAjMnIOERymY++fYOOFXAzHtpEiw6jXHzUF51rkwKAQhAAAIQmCuBqicu2X4SQXNdSLsGb7yAaRdOZgsBCEAAAp0jIOGRFSOnjDn769FF2xSnc\/CqLxgBU50dPSEAAQhAAAJn\/h9GEh8hDJ6FCSBgCqPCEQIQqEtgjw0Q0y6z8WNazLm72HYJYV4pRzm8YEwMO\/aIatSKnrBM85MAqjaDTvZqvIBx33nR916cqa6Tu8WiIQABCEAAAhAYEmi8gNEsJVh8Ux0GAQg0mgCTg0B3COjkZNrpSpF2xekOtdorbYWAqb1KAkAAAhCAAARiEZDwCGWx5phgXARMgpvKkowxQIAABCAwKwJFTleK+EgEzWrOCYyDgElgE1kCBCAAAQjMkYCERxGBMs1Hcea4jLYNjYCJs2NEhQAEIACBrhCQ8AhlXWEWYJ2NFzD6zaPsOvPq8nzk51vWhzIEIAABCECgNoFpJytF2yWCak+m7QGKz7\/xAqb4UpVeSUoAABAASURBVHZ6+r+15PI7PXaWer2eke2spQQBCEAAAqkTWB30jKzyOiU8ioqUSX6KU3kS3evYWAHjTk60JS7vUgkS1Ye0fcvLZv\/KirlkaSlkWGJBAAIQgEDDCRy\/adEc\/vKKObq+bCpNVcIjlFWaQDc7NVbASKTItC1KfVNdaLt+fd2cWFsz21tboUMTDwIQgAAEGkzgyEVb5pq9a+bYxRvVZjnpVKVMm0RQtRl0sldjBYzbDQkXl4+Z9vt9IxsMBjGHITYEIACBCQRomgeBA72BOXRB3xy0Vml8CY8yQmWcr+JUmkA3OzVewGhb3KMjP1U9BgEIQAACEJg7AQmPUDb3xbRnAo0XMBItOoXJWnsQM1MItIcAM4UABCoQGHeiUrZeImjC8LofOpvgZuQzqT2VtsYLmFRAsw4IQAACEEiUgIRHWbGS5684YxBJlPgf5FXOcx1Xn+fb9joETNt3MKn5sxgIQAACEKhKQOJFIqdq\/7b1a7yA0WZoU9oGlvlCAAIQgEBHCOjkJJRVRKb7pO6XFbu3slvjBYw2RWSV+qa60EY8CEAAAhCAQGkCeY+DStat3tIzRiKo9OC3dXD3SNUorzRla7yAkaLMs9Cb8iwb8AWR7EIbN7btt2PEtN02fkyz4aO\/VuwIMe2QjR\/TbPjor5h7rNjbdgUxLfbPWd\/OP7bd2Y4R02z4qK89Nnps2\/1+Y2LYIz9mJ1\/lddp2kvioYcdvWTRHb162gaq9\/PukIqisdEY2l2EaL2BERUpS5vJKMQhAAAIQgEAjCJQ8bTE5\/kcWtsyx3eP\/kJ4Eie6DzlR2a1edy3cpbbyA0cb4G6W86spsUln\/MrHxhQAEIACBOROY9\/A5giRPpEyqO3DrwBw0Ot8bvxjd\/5z5XqqbVPbbUso3XsDUhY14qUuQ\/hCAAAQgMJFAgEdIw++\/6BHUxIFo9AkkL2CyytRfPHkIQAACAQgQousEApzADE9nEDCl3knJC5hSNHCGAAQgAAEIlCWAgClLLIh\/4wWMTlDcYyClMtUFWT1BIJACAdYAAQjMlwCPkObCv\/ECRlQkWHxTXWi7sdczW9ZCxyUeBCAAAQg0m0DPXvtllWfJCUxldHU6Nl7A6MSlzgKL9n3b8rJ5w8qK+eelpaJd8DtDgH8hAAEItJrAnsVFs99e\/\/fZ+0ClhSBgKmGr26nxAqbuAov2P7y+bh69tmbusbVVtAt+EIAABCCQAIFte90\/Ya\/\/mxvj\/w7LxGXyCGkinliNjRcwenQ08RQmEJnlft\/IFgeDQBEJAwEIQAACbSAwsNf9vr0HnLRWab6cwFTCVrdT4wWMEy9KfSuzcImgMv74QgACEIAABFIn0Pb1NV7ASHzkWdvBM38IQAACEEiEgP5+S4hTGMVJBMksltF4AaNTl1mAYAwIQAACEJglgYTGkvAIZQlhib2UxguY2ACIDwEIQAACEKhFIMTpi2JIBNWaSLc6N17A6PERpzDdelOyWgjMggBjQCAYAYmPEIaAKbUljRcwTrwo9a3UKnGGAAQgAAEIxCLAr1HHIjsxbuMFjE5g8mziqio03mD7bEayEMJ8WgzNP6ZdZNnEtN02fmy70Y4R06608YubMWV9zQz+0wUhpt3TriGmfdHGj2kX2vix7Xo7Rkyz4aO+9trosc0O0azXtAt00XZOYErtq65VpTrM2tk\/dfHzs54H40EAAhCAAATyCEh3FNUok\/wUJy8+dfkEGi9gsqcvWobqlBYxJ3qK+HbJh7VCAAIQgEAYAhIeIUxPosLMqBtRGi9gstsg8SJRkq3PK8tP\/jLl83yogwAEIAABCNQhMOlUpWxbnXl0re+cBEzXMLNeCEAAAhBIlYBOX8oKlTx\/xUmVUYx1JS1gdPISAxoxIQABCEAAAo6AhEcIK\/QIyQ1KahovYPToJ2sIE965EIAABCDQFAJ5pylV65qypjbMo\/ECRmIla2XBSgApxqR+272eucnaJB\/aIAABCHScQJLL79lrv6zq4nT6UlWw+P0Up+ocutiv0QJGwsNtivIyVy6aqs808aJY71teNm9fWTGfXFpSEYMABCAAgY4Q2LO4aPbb6\/8+ex+osmQJjxA27RGS7mfO8uY5qS3Pv+11jRUw2ghfeCgvU31R6PJVnyL+D15fN4fX1sydt7aKuOMDAQjMgwBjQiACgW173T9hr\/+bGxsRoocJ6e5nuqfJVPYjq6x6mfJ+W6r5RgoYwdcm5EFXvdrz2vLq5Ossr93V7e33jeyiwcBVkUIAAhCAQAcIDOx1v2\/vASetVVmu\/xiobr7K+Oqje6PSLlkjBUyoDdCG+hYqLnE6S4CFQwACEDiHgB4f1RUu6q845wQvWaEP7LrvlezWSvekBUwrd4RJQwACEIBAqwhIeNS1L\/V6Ztp3YIpAkXiRiCni23YfBEybdpC5QgACEIBA4wjo9KSuvW1x0Ryr+CViAemKaNFanTVSwExSkNoktbsFkEIAAhCAAATmSUCnL3UFzP\/a2jJPnvAlYt33dP9zprJbs+pUVipT3rWlnJYRMDPloA3QRmRN9TOdCINBAAIQgAAEJhCQgKlrewcDc78pXyLW\/c+ZPx3VqaxUpnwXrLECRvC1EVlTPQYBCEAAAhBoCoHppy\/GFPVpypraMI9GC5hZAjxgB7tzJLNho7\/OtyPEtFts\/JhW9Ie7jt+Fdg0xLdb7x8W104\/+irnHiv0Zu4KYttfGj2nbNn5sE6eYZpcQ9bXbRo9tdohGveqevrj+Ib7E2ygwkSeDgIkMmPAQgAAE5k2A8eMSkACp8+HK9VWcuDNNKzoCJq39ZDUQgAAEIDBjAk6AhEhnPPVWD5e8gHFfAm71LjF5CLSaAJOHQNoEdHISwniEVO59krSAkXhxXwJWvhwavCEAAQhAAALTCUi8hDh9UZzpo+HhCCQtYNwiSbtNgNVDAAIQiEkghHhxMWLOM7XYSQsYnb6ktmGsBwIQgAAEIAABY5IWMNpgPTqSTRMzX+\/1zA3W1CesEQ0CEIAABJpMoGev\/bKqc9SjnxDGd2DK7UDyAkbCRSYRMwnNG5eXzatWVswHl5YmudEGAQhAAAKJEdizuGj22+v\/PnsfqLI0iRf3CKhOqjhVxk+2z5SFJS1gpokWn82j1tfNE9bWzH22tvxq8hCAAAQgkDiBbXvdP2Gv\/5sT\/l9EkxDUES3ZvpPGoW0ngaQFzM6lTi6t9PtGdvFgMNmRVghAAAIQSIrAwF73+\/YecNKat7DCWZ2chDAeIRVGPnRMWsC4R0c6iVF+uGL+gQAEIAABCAQkIPGSPUmpUlacgNNKPlTSAka7J+EiUx6DAAQg0BoCTLQ1BKqIlXF9WrPoBkw0eQHTAMZMAQIQgAAEEiagk5MQxiOkcm8SBEw5XnhDoCsEWCcEIFCQgMTLuBOVMvWKU3BI3CwBBIyFwAsCEIAABCBQlUAZkTLNt+ocutgPAdPFXW\/DmpkjBCAAgZYQ0MlJCOMRUrkNR8CU41XJ+zLbK7Z95fQjTUyb9qmhbrtFFP31ZTtCTHuGjR\/TbPjWv+q+T6b1X7eEYpoNH\/3VtyPENBs+6uuzNnpss0M06iXxMu29WaRdcRq1sIZPBgGTv0HUQgACEIAABAoRKCJOivoUGhCnIQEEzBAD\/0AAAhCAAASqEdDJSQhL4xFSNYZVeiFgqlCjDwQgAAEIQGBEQOKl6AnLJD\/FGYUkKUAAAVMAEi4QgAAEINAOAinPUn9V3lneOie15fm3vQ4B0\/YdZP4QgAAEIDBXApNOVcq2jVuIxIn+qrwzlX1flce1+X4p5ZMVMNrMrKW0cawFAhBoIgHm1EUCevQTwvgOTLl3T7ICxilRP52E5uu9nrnB2iQf2iAAAQhAID0CPXvtl1VdmcRL2ZOWPH\/FqToH3euq9m1rv2QFTNkNeePysnnVyor54NJS2a74Q6AxBJgIBCBQnsCexUWz317\/99n7QPnexuSJkbJ1X7MiSn2qjO\/30ZOHroiZZAWMNjFr\/iZn849aXzdPWFsz99nayjZRhgAEIACBhAls2+v+CXv939zYqLRKnZzUtY9bEfX6igLKTVr3vK6IF605WQGjTcyaFjzOVvp9I7t4MBjnQv1UAjhAAAIQaB+Bgb3u9+094KS1KrOXeNHpSR27lxVRhyYIKN3PJFCcqezmqjo\/75ddfYppsgImxc1iTRCAAAQg0DwCdYSL67vHiqjLpwgoiRZnPgXVqazUmcqpW1ICJvXNYn0QgAAEINA8AjqBCWH8FlK5vUXAlOOFNwQgAAEIQGAHAYkXd5JSJ1WcHYFnV2jlSAiYVm4bk4YABCAAgaYQqCNasn2bsqY2zAMB04ZdYo4QgAAEUibQ8rXp5CSE8Qip3BsBAVOOF94QgAAEIACBHQQkXrInKVXKirMjMIWJBBAwIzxPfpwx\/+dJceyLdzImtp2\/8C4T0\/SDFdN2233AjIHBXBjAnZ+\/4Xug6g0x5LXRbgWvggSq7lfB8LhBAAIQgAAEIACB8AQQMOGZEhEC5QjgDQEItJpAlcdFeX10ktNqEDOefPICxv1FQpfOmC\/DQQACEIBA4gQkPPIESdk6xUkcVdDlJS9ggtJKMxirggAEIACBGgQkPEJZjWl0rmuyAkYnLjLtaDZVHQYBCEAAAhAIQaDsScs4f4mgEPPpSoz5C5hIpP3\/H4TyGsalymMQgAAEIACBEAQkPMaJkjL1ihNiPl2JkayA6coGsk4IQAACEJgvAQmPUFZmJV33TVrA6NGRTl1cOmmzV\/s9s3qyN8mFNghAAAIQSJDA7l7PyKourcwpyyRfiaCqc+hiv2QFjESLNtRPXV71WTv6iWVz+CMr5ur\/Wso2UYYABCAAgXMIpFOxZ3HRLK+smL3Ly6bKfxIek4RJ0TbFqTJ+V\/skK2B08qJN9VOXV33Wrrpi3VxznzVzZN9WtokyBCAAAQgkTGB7a8usr62ZGzY2Kq1SwiOUVZpARzslK2DK7ufBS\/rmkLUDFwzKdsUfAhCYAwGGhEAoAqcGA3Oy3x9alZhFT1im+UkEVRm\/q32SFjDuxMWlXd1k1g0BCEAAAvEISHhMEydF2hUn3izTi5y0gElvu1hRcwgwEwhAAAJnCEh4hLIzEfm3CAEETBFK+EAAAhCAAATGEChyulLERyJozBBU5xBAwORAaUMVc4QABCAAgWYQkPAoIlCm+ShOM1bUjlkgYNqxT8wSAhCAAAQgAAGPQEUB40UgCwEIQAACEOgwAZ2chLJJGPW3zJzl+aktrz7VOgSM29n\/+2pjXvfWKHaPzxsT2\/Tn92KawxQrnXa0SrsxMIAB74G47wGJkCrXuFL7YgcY5z9pfIkT\/UatM5VtqLOvbPlsQ8IZBEzCm8vSIAABCEAgPgEJj3GipEy94lSdrYRN1b5t7dcJAdNFZdrWNyTzhgAEohIgeAQCEh6hLML0kg3ZCQGT7O6xMAhAAAIQmDuBMqcs43xv7vWMRNDcF9OiCSCWA3RdAAAQAElEQVRgWrRZTBUCrSfAAiCQIAEJj3HCpGj91xYXzecq\/s8kE0RaaEkImEKYcIIABCAAAQjkE5CAqWsXb22Zyyb8zyT1HRd9HcKZym42qnP5LqUImC7tNmuFAAQgAIHgBE7ZiHVt12BgLuz3baTxL4kWZ76X6lR2qfJdMATMaJdXV683q6tfG5VIIAABCECgKwR6vZ6RVV2vTl\/qChj1V5yqc+hiPwTMaNePHn25OXz4+ebqq98+qomQEBICEIAABBpHYM\/iotm\/smL2VfwOioRHKGscnAZPCAEz2pyrrnqiueaanzZHjhwc1ZBAAAIQgEAXCGxvbZkTa2tmc8J3UCZx0OlJCJMImjROl9vy1o6AGVE5ePAKc+jQFebAgTuMakggAAEIQKALBAaDgen3++aktSrrlfBAwFQhV69PZwSMvqUtq4eL3hCAAAQg0D0Ck1csARPKJo9Eq0+gEwJG38x25i+ePAQgAAEIQAAC7STQCQHTzq1h1hCAAATOEODfZhMI8fhIMXSK0+yVNmt2CJhm7QezgQAEIACBlhGQ8JAAqWuK07Klz3W6CJi54mdwCLSBAHOEAAQmEZDwCGWTxqFtJwEEzE4elCAAAQhAAAKlCNQ9eXH9JYJKDdxxZwTM6A1wt7s81exeeEwU+6wdI7Zdb8eIae4HLFZqpz\/2Farh1MONiWmX2YnGNBu+9a9X2xXEtOfa+DHt\/jZ+bLND8GoZgdN2vhIfIcyG4lWQAAKmICjcIAABCEAAAnkEQn2wkwDKi09dPoHOCJjqfwMmHxy1EIAABCAAARFAwIjC7K0zAmb2aBkRAhCAAAS6QIBHSGN2OXI1AiYyYMJDAAIQgEDaBDiBmc\/+ImDmw51RIQABCEAgLoGZRUfAzAz1joEQMDtwUIAABCAAAQiUI8AjpHK8QnkjYEYke72ekY2KJBCAAATqEaB3awjo2i+rOmFOYKqSq9cPATPit2952exfWTGXLC2NakggAAEIQKALBPYsLg6v\/7oPVFkvAqYKtfp9EDAjhtevr5sTa2tme2trVEMCgVYTYPIQgEBBArru6\/q\/ubFRsMdONx4h7eQxqxICZkS63+8b2WAwGNWQQAACEIBAFwjouq\/r\/0l7H+jCelNZY\/ICRn\/ATpbKhrVmHUwUAhCAQEcI8AhpPhudvIC57rrrjLP5IGZUCEAAAhBImYD+FwAhRIzipMwp9NpSFTChOZ2Np2+q64u+Ss9WBswobpvjC0Xb17A66Jmrb1gySrWeGLbQ65nzl5aM0hjx274Hm5bPe5eWjNIYfBRz247xMTuGUpVD2602\/s02vtLQsRUv9h7PYozYa4gdX4xkEh6hTPGwYgR2FXPDyxHQD8TSpZe6YvC07fEFpO1rWD0lARNvj8Vol725nc\/7SChyTcLlvRH5aNAtuwcfjziGhEs\/YvzYP2diFHuMtscXI1mI0xfFkAhSvPlae0ZHwIz2Sj9IRWzkPvybMUX8y\/q0Pb7W29Q16ESliLn5S8gU8Xc+Ok0pam4MCZmifcS2qLn4Rf3L+lWNL2FSxFz8Ir6+j05TipobQ0KmaB+JkqLm4hf1d35F98LFL+pfxS\/2GE2L7+ZTNtXPsL0pmLqGgClHflc59\/S8Dxw4MPztI\/3+v\/4OzDSTnygoneZbpV1x2xxfa27qGg5\/ecUUsaPry9oCo7SIv\/PZs7Jiitrtls+MobRoH7Etak3dg5dZRkXstSM+Sov4O5832\/hF7Z2jMZQW7fN1G7+o3TiKr7RoH\/k1ZY81j3m8jzRuKCs7f\/nrt5F0XxheBKb8Iz\/5711eNsv2vVHX9i4vD+9HijtlaJotgV3WOv3SG+Uf\/uEfzDXXXIPBgPcA7wHeAx1\/D+h+UPSmGOP+UWb8ovNM1a\/zAkYbqzfhoUOHDAYD3gNdfw+w\/q7\/DOh+oPtCUZN\/SGaKV3TsrvshYLr+DmD9EIAABCAAgRYSQMC0cNOYcroEWBkEIAABCBQjgIApxgkvCEAAAhCAAAQaRAAB06DNmP9UmIEjsLq6at785je7IikEIBCJwN\/\/\/d+bZz3rWebGG2+MMsKHPvQh8\/73vz9KbILOlwACZr78c0fX\/\/rgi1\/8Ym5bWyq3trbMDTfcEGW6p0+fNq961avMX\/7lX0aJr6C33nqr+fd\/\/3dlg5vYfO1rXzNaR\/DgBIRAYAJ\/8zd\/Y2Jdj\/7xH\/\/RvPa1rzW\/8iu\/Ym5\/+9sHnrkxEkevec1rzB\/8wR+Yt7\/97cHjE3C+BBolYOaLotjon\/70p83P\/MzPmB\/90R81733ve03om5DivfOd7zRPfepTzec+9zkT4z+t4WlPe5o5fPiwec5znhP04nTLLbeY3\/7t3zaPeMQjzCMf+Ujz6le\/OugSxEfi5WMf+5j5ju\/4jqCx\/WCLi4vDT4QSG359iLwu2r\/5m79pfvAHf9A8\/elPN9qPEHFTi\/FXf\/VX5p\/+6Z+iLMu9T6+44gpz3\/veN8rNzR\/j4MGD5oMf\/GCUtSjoqVOnhmv4yle+omIQ08+a4u7fv9\/82q\/9mnnlK18Z9FqhSd7nPvcxy8vL5i1veUvwa+n29rb5+Mc\/bl760pcOr0kSYogYUU\/HdqWzlPgr0Zv\/F3\/xF82VV15pHv7wh5s\/\/\/M\/N6FvcAsLC0bi4vGPf7z5iZ\/4ieAiRuLol37pl8yP\/\/iPmz\/7sz8zF1xwgfm+7\/s+8+53vzsIwD\/6oz8yX\/rSl8z73vc+o6PbpzzlKUHiKoguqBIvuij9+q\/\/epRPbBpHdumllxpZjE+eEnea\/xve8AbzG7\/xG+ZP\/\/RPjT4lan0aO4Tp5vmOd7xj+P5UXF28tS8hYufF0Bh\/+7d\/a0LeQC+66CLzjGc8I4qIkQD+5Cc\/aT760Y+al7zkJUaC8gtf+ELe0irXaQydpmqc5z\/\/+cMxNjY2Kscb11Ei4\/d\/\/\/fNf\/7nf5rLLrtsnFvp+k996lPmqquuMne\/+92N9uLaa681d7zjHUvHmdThdre73fBD1Gc\/+1nzute9LqiI2bNnz\/AaqpMd2Yte9CKjnwNdxyfNqaVtnZw2Aqbgtuv57F\/8xV+YF7\/4xUbiQickL3\/5y40+qev7ErphFAyV66ZPC7oJqHFhIY6Ikdh6\/etfb5773OcafSLUJ6tf\/dVfHX66er69wNY9CdBjER3Z6qajC9Pu3buHYkacdIOoKwZ0DCyh9cIXvnAoXnTh1vFzjE+2CwsL5ru+67vM8ePHTd291Z6OM4kksdda9Cl0nF\/Zev3ZeM37BS94gXnZy15mPvGJT5i9e\/eWDVPIX+\/bP\/zDPxyKAa2nUKcpTvp5+MAHPjAU88985jODi5ibb77ZDAYDo\/eoPozoFOA\/\/uM\/psyqXLMeoZ48eXLY6UEPetBwrKuvvjroya3eNxIvGkSnebt27TKhhOS97nWvoSB6whOeMJy7xIti67thdX+WNV9nulY8x54ExxAxbgyliBhRSMsQMAX3Uxc8XVSzF2jV6YfvjW98Y8FI57pJOHz7t3+7ud\/97md+6qd+ykgonThxYvgYSWIp1EnMTTfdZGQrKys7JvGoRz1qeAqjI\/sdDSULuhDpREefct72treZxz3uceb7v\/\/7h2Pqk7lOrySiSoY9666Tr+uvv96ItW4+unDrU664nXUKmNHx9gMe8ADzW7\/1W0b7HzD0jlALCwvmSU96kvnIRz5iQp0CLCwsmEc\/+tFDga3TMN3czjvvvB3jhig48bK+vj78ImaoMfTpWd+L0LwluEOLmPvf\/\/7D5ev9ow8h3\/iN32gkBoaVgf7RGHe9612Hfxr+85\/\/vNH76R73uIeRYNVf\/q47jOarnwHFESeJl5BCUj9j2lf9zB09etQ8+9nPNn\/yJ38y\/F7JJZdcomFvs5o5XTt0HUXE1ATZse4ImIIbrk+0+n9eZL+XoovfE5\/4RPOe97zHuE9bBUOeddNzeD3SkTi68sorjY6df\/iHf9g85CEPMf\/yL\/9i9MOtC1R27LMBCmYUR19O1dGw32VhYWE41le\/+lW\/unRe8fV4Sp+cxUOPSfTtfwmXn\/\/5nzcaWwKqdOBRB3HSc3gJmMc+9rFGFzvdDLQHI5fgicTdAx\/4QKM9futb32p0yhR8EBtQ7LT3YmeLtV8SFn\/8x39s9L7V3PWYpI54zJuQxtANUzc5\/RZJKPGSHeu7v\/u7h6eGIUWM3jO\/8zu\/M3zf++NpTRLfeqzn11fJ6+f5537u54anhd\/yLd8y\/KKqhIDeszrJqLsf+nnSX4DVtcGJl9B78bCHPczo1FasJOTFQdc5cVI+pOlnICtiJNJ03Qs5HicxIXdtvrEQMAX53+EOdzC6kL7iFa8wec+xdbE6\/\/zzC0bb6bawsDD8TsqTn\/xk83u\/93vD0xBd4PRoRN8h0SmALrg6kt7Zs1xJP7iPecxjjJ4FZ4+A9SlLF5ByEc\/1vstd7jL8lKZn5zqC1hG9vD784Q8bfcoVJ5WrmhMxuojq06w+qVeNVaTfwsLC8MvC+r7K0tKS0eOwH\/mRHzFZEVgk1jQfrUef1Kf5FWnXp+e73e1uw0\/NOgmTiNEjpSJ9i\/q4MWKKFzcX\/ey5k5hrr73WVbu0Uqr35sLCwtm+n\/nMZ8xf\/\/VfG+31d37nd56tD5ERe\/czp59jPc678MILa4WWYNS1IZZ4Ufxv+7ZvM9\/0Td9k7n3ve5t\/\/dd\/Nb\/7u787PNl717veVWvu4zrrGuREjL5PpxMmfZdLYm1cnyr1uhbqi8n6HqC+VF8lBn3mTwABU2IP9JtH+v9UKNUNTJ8KdFqiHzTdIBYWbrsYlgg7dF1YOCNi9Lz5J3\/yJ40upnoco2fnv\/zLvzz8leFv\/uZvHvrW+UfxH\/zgBxvdhHU6ogurfoC1hiNHjtQJvaOvHrnok6a+dKvvvyi+Po3qorjDsUJBIkYX0je96U3DX4\/UPlQIU6qL5q3vSuixhk42JM5KBSjgrBuaHklKnBVwn+ii+ermo3RhYWH4+KKueMwOqNhujGxbjLJEjG5od7rTnYKH1xdVddKgL+br\/SqBEXIQfb\/mB37gB4xONPSF7Z\/92Z8dno6FGCO2kJR4uOc97zn8rUXxkbjTB6EQc8+L4USMroFq1wmTxKbyoUwnO9rvhz70oUYnrKHiEme2BBAwJXjrgq0vvX7v936v0SMefcKV2NDFSM+7S4TKdV1YOFfE5DrWqHRr0Jz1CUTP5fVrhnrEoHyN0Du66iKkT\/76zRf9ZoQeNehLwzucahQkYtzjJP32Qo1Q9bsGivAN3\/ANRl+6lXANFDK5MBKOoYWYIH3rt36rUewY4kXxFVunFvoCrB6BhvxZ0M90TCGp+HqUqmvd5ZdfPvxOT2hBIUa+6fqh65N+ISDGWHqUrVOlGOLIXwf5uAQQMCX56odZv+asUwudvuh4U8+hS4YZ676wcJuIed7znhflj8HpgvA93\/M9w99W0B9r0ycRPb4YO6mKDTox0onFj\/3Yj5mLL764YpTx0LR8TQAAA0pJREFU3SRi9GVIfdF5vBctEJhOQOJdp3qhT178kSVMFV\/XEL++LXnNW9eN2I9tHQ9dpxYWqp9quzh5qR4hSfRpjLx26tpBAAHTwH1aWDgjYnSyUODG38AVzG5KuiHo+0GzG5GRIAABCECgCQQQME3YhZw5LCwsmKpfCs4JRxUEIAABCEAgKQK7aq+GABCAAAQgAAEIQGDGBBAwMwbOcBCAAAQgAAERwOoRQMDU40dvCEAAAhCAAATmQAABMwfoDAkBCEBg\/gSYAQTaTQAB0+79Y\/YtIaD\/J07eVMfV5\/mGrpvn2KHXQjwIQKB7BBAw3dtzVjwnAjEEQ4yYs8LT5rnPihHjQAAC4wkgYMazoQUCQQnoDx9y0w6KlGAQgECHCSBgOrz53V5681YvceObm6HqXF6pK\/upy6s9a2rzbVK7a\/P9lffrlVedzM+rLFOdM5V98+uVd23Ky1zZpaqTqexSl1cZgwAEuksAAdPdvWflcyAw7hRGN2W1+aY6TVF1Lq9UZVfvUlensm\/OX+3OVOd8lHf1SlVWm\/K+uXq1Ke\/aVHZ5l6pd9UpdnUtVpzaVXeryalPeN9XJT6a8a1MZgwAEuk0AATOn\/WdYCGQJ6Abtm9+uG7falPr1VfJ+DD+fjaXxnPlteX2cn1LfN5vP6+v7qL9vftu0vr4veQhAIH0CCJj095gVNoyAbsS6SWenpfqsZX1mVdb8\/LlMGreM76Q4avPHdHnVYxCAAARGBM4mCJizKMhAYHYEdHPWjX\/SiH678kX6TIrn2hTL5Wedlh27rP+s18N4EIDA\/AggYObHnpE7TkCCxCFQXjdr31SndtW5vFKVVS9zZb9O9c78dvnIVOfax6Xyka+zcX6qH+ebrVcs1amPTHnVybJl1cnkozYMAo0hwEQaQwAB05itYCIpExh3I\/brlffN8VCdyyvNK2fr5OdMbb759S7vUvn5eZWdqV55pVlTvW+u3a9T3tW7VHWybFl1Mr\/e5UkhAAEIiAACRhQwCEAAAu0gwCwhAIERAQTMCAQJBCAAAQhAAALtIYCAac9eMVMIzJ8AM4AABCDQEAIImIZsBNOAAAQgAAEIQKA4AQRMcVZ4zp8AM4AABCAAAQgMCfx\/AAAA\/\/9af1WBAAAABklEQVQDABDWuRvQHaluAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:31138164]
%   data: {"dataType":"text","outputData":{"text":"[16:34:20][INFO]  --- R05 | Section 4: Generate with Markov Model and Evaluate  [Research L4] ---\n","truncated":false}}
%---
%[output:7023eb58]
%   data: {"dataType":"text","outputData":{"text":"[16:34:20][INFO]  Generating 300 SMILES with the bigram Markov model ...\n","truncated":false}}
%---
%[output:4ec7ef71]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   0% (  1\/300) Generating (Markov)\r[----------]   1% (  2\/300) Generating (Markov)\r[----------]   1% (  3\/300) Generating (Markov)\r[----------]   1% (  4\/300) Generating (Markov)\r[----------]   2% (  5\/300) Generating (Markov)\r[----------]   2% (  6\/300) Generating (Markov)\r[----------]   2% (  7\/300) Generating (Markov)\r[----------]   3% (  8\/300) Generating (Markov)\r[----------]   3% (  9\/300) Generating (Markov)\r[----------]   3% ( 10\/300) Generating (Markov)\r[----------]   4% ( 11\/300) Generating (Markov)\r[----------]   4% ( 12\/300) Generating (Markov)\r[----------]   4% ( 13\/300) Generating (Markov)\r[----------]   5% ( 14\/300) Generating (Markov)\r[#---------]   5% ( 15\/300) Generating (Markov)\r[#---------]   5% ( 16\/300) Generating (Markov)\r[#---------]   6% ( 17\/300) Generating (Markov)\r[#---------]   6% ( 18\/300) Generating (Markov)\r[#---------]   6% ( 19\/300) Generating (Markov)\r[#---------]   7% ( 20\/300) Generating (Markov)\r[#---------]   7% ( 21\/300) Generating (Markov)\r[#---------]   7% ( 22\/300) Generating (Markov)\r[#---------]   8% ( 23\/300) Generating (Markov)\r[#---------]   8% ( 24\/300) Generating (Markov)\r[#---------]   8% ( 25\/300) Generating (Markov)\r[#---------]   9% ( 26\/300) Generating (Markov)\r[#---------]   9% ( 27\/300) Generating (Markov)\r[#---------]   9% ( 28\/300) Generating (Markov)\r[#---------]  10% ( 29\/300) Generating (Markov)\r[#---------]  10% ( 30\/300) Generating (Markov)\r[#---------]  10% ( 31\/300) Generating (Markov)\r[#---------]  11% ( 32\/300) Generating (Markov)\r[#---------]  11% ( 33\/300) Generating (Markov)\r[#---------]  11% ( 34\/300) Generating (Markov)\r[#---------]  12% ( 35\/300) Generating (Markov)\r[#---------]  12% ( 36\/300) Generating (Markov)\r[#---------]  12% ( 37\/300) Generating (Markov)\r[#---------]  13% ( 38\/300) Generating (Markov)\r[#---------]  13% ( 39\/300) Generating (Markov)\r[#---------]  13% ( 40\/300) Generating (Markov)\r[#---------]  14% ( 41\/300) Generating (Markov)\r[#---------]  14% ( 42\/300) Generating (Markov)\r[#---------]  14% ( 43\/300) Generating (Markov)\r[#---------]  15% ( 44\/300) Generating (Markov)\r[##--------]  15% ( 45\/300) Generating (Markov)\r[##--------]  15% ( 46\/300) Generating (Markov)\r[##--------]  16% ( 47\/300) Generating (Markov)\r[##--------]  16% ( 48\/300) Generating (Markov)\r[##--------]  16% ( 49\/300) Generating (Markov)\r[##--------]  17% ( 50\/300) Generating (Markov)\r[##--------]  17% ( 51\/300) Generating (Markov)\r[##--------]  17% ( 52\/300) Generating (Markov)\r[##--------]  18% ( 53\/300) Generating (Markov)\r[##--------]  18% ( 54\/300) Generating (Markov)\r[##--------]  18% ( 55\/300) Generating (Markov)\r[##--------]  19% ( 56\/300) Generating (Markov)\r[##--------]  19% ( 57\/300) Generating (Markov)\r[##--------]  19% ( 58\/300) Generating (Markov)\r[##--------]  20% ( 59\/300) Generating (Markov)\r[##--------]  20% ( 60\/300) Generating (Markov)\r[##--------]  20% ( 61\/300) Generating (Markov)\r[##--------]  21% ( 62\/300) Generating (Markov)\r[##--------]  21% ( 63\/300) Generating (Markov)\r[##--------]  21% ( 64\/300) Generating (Markov)\r[##--------]  22% ( 65\/300) Generating (Markov)\r[##--------]  22% ( 66\/300) Generating (Markov)\r[##--------]  22% ( 67\/300) Generating (Markov)\r[##--------]  23% ( 68\/300) Generating (Markov)\r[##--------]  23% ( 69\/300) Generating (Markov)\r[##--------]  23% ( 70\/300) Generating (Markov)\r[##--------]  24% ( 71\/300) Generating (Markov)\r[##--------]  24% ( 72\/300) Generating (Markov)\r[##--------]  24% ( 73\/300) Generating (Markov)\r[##--------]  25% ( 74\/300) Generating (Markov)\r[###-------]  25% ( 75\/300) Generating (Markov)\r[###-------]  25% ( 76\/300) Generating (Markov)\r[###-------]  26% ( 77\/300) Generating (Markov)\r[###-------]  26% ( 78\/300) Generating (Markov)\r[###-------]  26% ( 79\/300) Generating (Markov)\r[###-------]  27% ( 80\/300) Generating (Markov)\r[###-------]  27% ( 81\/300) Generating (Markov)\r[###-------]  27% ( 82\/300) Generating (Markov)\r[###-------]  28% ( 83\/300) Generating (Markov)\r[###-------]  28% ( 84\/300) Generating (Markov)\r[###-------]  28% ( 85\/300) Generating (Markov)\r[###-------]  29% ( 86\/300) Generating (Markov)\r[###-------]  29% ( 87\/300) Generating (Markov)\r[###-------]  29% ( 88\/300) Generating (Markov)\r[###-------]  30% ( 89\/300) Generating (Markov)\r[###-------]  30% ( 90\/300) Generating (Markov)\r[###-------]  30% ( 91\/300) Generating (Markov)\r[###-------]  31% ( 92\/300) Generating (Markov)\r[###-------]  31% ( 93\/300) Generating (Markov)\r[###-------]  31% ( 94\/300) Generating (Markov)\r[###-------]  32% ( 95\/300) Generating (Markov)\r[###-------]  32% ( 96\/300) Generating (Markov)\r[###-------]  32% ( 97\/300) Generating (Markov)\r[###-------]  33% ( 98\/300) Generating (Markov)\r[###-------]  33% ( 99\/300) Generating (Markov)\r[###-------]  33% (100\/300) Generating (Markov)\r[###-------]  34% (101\/300) Generating (Markov)\r[###-------]  34% (102\/300) Generating (Markov)\r[###-------]  34% (103\/300) Generating (Markov)\r[###-------]  35% (104\/300) Generating (Markov)\r[####------]  35% (105\/300) Generating (Markov)\r[####------]  35% (106\/300) Generating (Markov)\r[####------]  36% (107\/300) Generating (Markov)\r[####------]  36% (108\/300) Generating (Markov)\r[####------]  36% (109\/300) Generating (Markov)\r[####------]  37% (110\/300) Generating (Markov)\r[####------]  37% (111\/300) Generating (Markov)\r[####------]  37% (112\/300) Generating (Markov)\r[####------]  38% (113\/300) Generating (Markov)\r[####------]  38% (114\/300) Generating (Markov)\r[####------]  38% (115\/300) Generating (Markov)\r[####------]  39% (116\/300) Generating (Markov)\r[####------]  39% (117\/300) Generating (Markov)\r[####------]  39% (118\/300) Generating (Markov)\r[####------]  40% (119\/300) Generating (Markov)\r[####------]  40% (120\/300) Generating (Markov)\r[####------]  40% (121\/300) Generating (Markov)\r[####------]  41% (122\/300) Generating (Markov)\r[####------]  41% (123\/300) Generating (Markov)\r[####------]  41% (124\/300) Generating (Markov)\r[####------]  42% (125\/300) Generating (Markov)\r[####------]  42% (126\/300) Generating (Markov)\r[####------]  42% (127\/300) Generating (Markov)\r[####------]  43% (128\/300) Generating (Markov)\r[####------]  43% (129\/300) Generating (Markov)\r[####------]  43% (130\/300) Generating (Markov)\r[####------]  44% (131\/300) Generating (Markov)\r[####------]  44% (132\/300) Generating (Markov)\r[####------]  44% (133\/300) Generating (Markov)\r[####------]  45% (134\/300) Generating (Markov)\r[#####-----]  45% (135\/300) Generating (Markov)\r[#####-----]  45% (136\/300) Generating (Markov)\r[#####-----]  46% (137\/300) Generating (Markov)\r[#####-----]  46% (138\/300) Generating (Markov)\r[#####-----]  46% (139\/300) Generating (Markov)\r[#####-----]  47% (140\/300) Generating (Markov)\r[#####-----]  47% (141\/300) Generating (Markov)\r[#####-----]  47% (142\/300) Generating (Markov)\r[#####-----]  48% (143\/300) Generating (Markov)\r[#####-----]  48% (144\/300) Generating (Markov)\r[#####-----]  48% (145\/300) Generating (Markov)\r[#####-----]  49% (146\/300) Generating (Markov)\r[#####-----]  49% (147\/300) Generating (Markov)\r[#####-----]  49% (148\/300) Generating (Markov)\r[#####-----]  50% (149\/300) Generating (Markov)\r[#####-----]  50% (150\/300) Generating (Markov)\r[#####-----]  50% (151\/300) Generating (Markov)\r[#####-----]  51% (152\/300) Generating (Markov)\r[#####-----]  51% (153\/300) Generating (Markov)\r[#####-----]  51% (154\/300) Generating (Markov)\r[#####-----]  52% (155\/300) Generating (Markov)\r[#####-----]  52% (156\/300) Generating (Markov)\r[#####-----]  52% (157\/300) Generating (Markov)\r[#####-----]  53% (158\/300) Generating (Markov)\r[#####-----]  53% (159\/300) Generating (Markov)\r[#####-----]  53% (160\/300) Generating (Markov)\r[#####-----]  54% (161\/300) Generating (Markov)\r[#####-----]  54% (162\/300) Generating (Markov)\r[#####-----]  54% (163\/300) Generating (Markov)\r[#####-----]  55% (164\/300) Generating (Markov)\r[######----]  55% (165\/300) Generating (Markov)\r[######----]  55% (166\/300) Generating (Markov)\r[######----]  56% (167\/300) Generating (Markov)\r[######----]  56% (168\/300) Generating (Markov)\r[######----]  56% (169\/300) Generating (Markov)\r[######----]  57% (170\/300) Generating (Markov)\r[######----]  57% (171\/300) Generating (Markov)\r[######----]  57% (172\/300) Generating (Markov)\r[######----]  58% (173\/300) Generating (Markov)\r[######----]  58% (174\/300) Generating (Markov)\r[######----]  58% (175\/300) Generating (Markov)\r[######----]  59% (176\/300) Generating (Markov)\r[######----]  59% (177\/300) Generating (Markov)\r[######----]  59% (178\/300) Generating (Markov)\r[######----]  60% (179\/300) Generating (Markov)\r[######----]  60% (180\/300) Generating (Markov)\r[######----]  60% (181\/300) Generating (Markov)\r[######----]  61% (182\/300) Generating (Markov)\r[######----]  61% (183\/300) Generating (Markov)\r[######----]  61% (184\/300) Generating (Markov)\r[######----]  62% (185\/300) Generating (Markov)\r[######----]  62% (186\/300) Generating (Markov)\r[######----]  62% (187\/300) Generating (Markov)\r[######----]  63% (188\/300) Generating (Markov)\r[######----]  63% (189\/300) Generating (Markov)\r[######----]  63% (190\/300) Generating (Markov)\r[######----]  64% (191\/300) Generating (Markov)\r[######----]  64% (192\/300) Generating (Markov)\r[######----]  64% (193\/300) Generating (Markov)\r[######----]  65% (194\/300) Generating (Markov)\r[#######---]  65% (195\/300) Generating (Markov)\r[#######---]  65% (196\/300) Generating (Markov)\r[#######---]  66% (197\/300) Generating (Markov)\r[#######---]  66% (198\/300) Generating (Markov)\r[#######---]  66% (199\/300) Generating (Markov)\r[#######---]  67% (200\/300) Generating (Markov)\r[#######---]  67% (201\/300) Generating (Markov)\r[#######---]  67% (202\/300) Generating (Markov)\r[#######---]  68% (203\/300) Generating (Markov)\r[#######---]  68% (204\/300) Generating (Markov)\r[#######---]  68% (205\/300) Generating (Markov)\r[#######---]  69% (206\/300) Generating (Markov)\r[#######---]  69% (207\/300) Generating (Markov)\r[#######---]  69% (208\/300) Generating (Markov)\r[#######---]  70% (209\/300) Generating (Markov)\r[#######---]  70% (210\/300) Generating (Markov)\r[#######---]  70% (211\/300) Generating (Markov)\r[#######---]  71% (212\/300) Generating (Markov)\r[#######---]  71% (213\/300) Generating (Markov)\r[#######---]  71% (214\/300) Generating (Markov)\r[#######---]  72% (215\/300) Generating (Markov)\r[#######---]  72% (216\/300) Generating (Markov)\r[#######---]  72% (217\/300) Generating (Markov)\r[#######---]  73% (218\/300) Generating (Markov)\r[#######---]  73% (219\/300) Generating (Markov)\r[#######---]  73% (220\/300) Generating (Markov)\r[#######---]  74% (221\/300) Generating (Markov)\r[#######---]  74% (222\/300) Generating (Markov)\r[#######---]  74% (223\/300) Generating (Markov)\r[#######---]  75% (224\/300) Generating (Markov)\r[########--]  75% (225\/300) Generating (Markov)\r[########--]  75% (226\/300) Generating (Markov)\r[########--]  76% (227\/300) Generating (Markov)\r[########--]  76% (228\/300) Generating (Markov)\r[########--]  76% (229\/300) Generating (Markov)\r[########--]  77% (230\/300) Generating (Markov)\r[########--]  77% (231\/300) Generating (Markov)\r[########--]  77% (232\/300) Generating (Markov)\r[########--]  78% (233\/300) Generating (Markov)\r[########--]  78% (234\/300) Generating (Markov)\r[########--]  78% (235\/300) Generating (Markov)\r[########--]  79% (236\/300) Generating (Markov)\r[########--]  79% (237\/300) Generating (Markov)\r[########--]  79% (238\/300) Generating (Markov)\r[########--]  80% (239\/300) Generating (Markov)\r[########--]  80% (240\/300) Generating (Markov)\r[########--]  80% (241\/300) Generating (Markov)\r[########--]  81% (242\/300) Generating (Markov)\r[########--]  81% (243\/300) Generating (Markov)\r[########--]  81% (244\/300) Generating (Markov)\r[########--]  82% (245\/300) Generating (Markov)\r[########--]  82% (246\/300) Generating (Markov)\r[########--]  82% (247\/300) Generating (Markov)\r[########--]  83% (248\/300) Generating (Markov)\r[########--]  83% (249\/300) Generating (Markov)\r[########--]  83% (250\/300) Generating (Markov)\r[########--]  84% (251\/300) Generating (Markov)\r[########--]  84% (252\/300) Generating (Markov)\r[########--]  84% (253\/300) Generating (Markov)\r[########--]  85% (254\/300) Generating (Markov)\r[#########-]  85% (255\/300) Generating (Markov)\r[#########-]  85% (256\/300) Generating (Markov)\r[#########-]  86% (257\/300) Generating (Markov)\r[#########-]  86% (258\/300) Generating (Markov)\r[#########-]  86% (259\/300) Generating (Markov)\r[#########-]  87% (260\/300) Generating (Markov)\r[#########-]  87% (261\/300) Generating (Markov)\r[#########-]  87% (262\/300) Generating (Markov)\r[#########-]  88% (263\/300) Generating (Markov)\r[#########-]  88% (264\/300) Generating (Markov)\r[#########-]  88% (265\/300) Generating (Markov)\r[#########-]  89% (266\/300) Generating (Markov)\r[#########-]  89% (267\/300) Generating (Markov)\r[#########-]  89% (268\/300) Generating (Markov)\r[#########-]  90% (269\/300) Generating (Markov)\r[#########-]  90% (270\/300) Generating (Markov)\r[#########-]  90% (271\/300) Generating (Markov)\r[#########-]  91% (272\/300) Generating (Markov)\r[#########-]  91% (273\/300) Generating (Markov)\r[#########-]  91% (274\/300) Generating (Markov)\r[#########-]  92% (275\/300) Generating (Markov)\r[#########-]  92% (276\/300) Generating (Markov)\r[#########-]  92% (277\/300) Generating (Markov)\r[#########-]  93% (278\/300) Generating (Markov)\r[#########-]  93% (279\/300) Generating (Markov)\r[#########-]  93% (280\/300) Generating (Markov)\r[#########-]  94% (281\/300) Generating (Markov)\r[#########-]  94% (282\/300) Generating (Markov)\r[#########-]  94% (283\/300) Generating (Markov)\r[#########-]  95% (284\/300) Generating (Markov)\r[##########]  95% (285\/300) Generating (Markov)\r[##########]  95% (286\/300) Generating (Markov)\r[##########]  96% (287\/300) Generating (Markov)\r[##########]  96% (288\/300) Generating (Markov)\r[##########]  96% (289\/300) Generating (Markov)\r[##########]  97% (290\/300) Generating (Markov)\r[##########]  97% (291\/300) Generating (Markov)\r[##########]  97% (292\/300) Generating (Markov)\r[##########]  98% (293\/300) Generating (Markov)\r[##########]  98% (294\/300) Generating (Markov)\r[##########]  98% (295\/300) Generating (Markov)\r[##########]  99% (296\/300) Generating (Markov)\r[##########]  99% (297\/300) Generating (Markov)\r[##########]  99% (298\/300) Generating (Markov)\r[##########] 100% (299\/300) Generating (Markov)\r[##########] 100% (300\/300) Generating (Markov)\n","truncated":false}}
%---
%[output:381c414f]
%   data: {"dataType":"text","outputData":{"text":"[16:34:21][INFO]  Validating the Markov SMILES with RDKit ...\n","truncated":false}}
%---
%[output:11e73f6e]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   0% (  1\/300) Validating (Markov)\r[----------]   1% (  2\/300) Validating (Markov)\r[----------]   1% (  3\/300) Validating (Markov)\r[----------]   1% (  4\/300) Validating (Markov)\r[----------]   2% (  5\/300) Validating (Markov)\r[----------]   2% (  6\/300) Validating (Markov)\r[----------]   2% (  7\/300) Validating (Markov)\r[----------]   3% (  8\/300) Validating (Markov)\r[----------]   3% (  9\/300) Validating (Markov)\r[----------]   3% ( 10\/300) Validating (Markov)\r[----------]   4% ( 11\/300) Validating (Markov)\r[----------]   4% ( 12\/300) Validating (Markov)\r[----------]   4% ( 13\/300) Validating (Markov)\r[----------]   5% ( 14\/300) Validating (Markov)\r[#---------]   5% ( 15\/300) Validating (Markov)\r[#---------]   5% ( 16\/300) Validating (Markov)\r[#---------]   6% ( 17\/300) Validating (Markov)\r[#---------]   6% ( 18\/300) Validating (Markov)\r[#---------]   6% ( 19\/300) Validating (Markov)\r[#---------]   7% ( 20\/300) Validating (Markov)\r[#---------]   7% ( 21\/300) Validating (Markov)\r[#---------]   7% ( 22\/300) Validating (Markov)\r[#---------]   8% ( 23\/300) Validating (Markov)\r[#---------]   8% ( 24\/300) Validating (Markov)\r[#---------]   8% ( 25\/300) Validating (Markov)\r[#---------]   9% ( 26\/300) Validating (Markov)\r[#---------]   9% ( 27\/300) Validating (Markov)\r[#---------]   9% ( 28\/300) Validating (Markov)\r[#---------]  10% ( 29\/300) Validating (Markov)\r[#---------]  10% ( 30\/300) Validating (Markov)\r[#---------]  10% ( 31\/300) Validating (Markov)\r[#---------]  11% ( 32\/300) Validating (Markov)\r[#---------]  11% ( 33\/300) Validating (Markov)\r[#---------]  11% ( 34\/300) Validating (Markov)\r[#---------]  12% ( 35\/300) Validating (Markov)\r[#---------]  12% ( 36\/300) Validating (Markov)\r[#---------]  12% ( 37\/300) Validating (Markov)\r[#---------]  13% ( 38\/300) Validating (Markov)\r[#---------]  13% ( 39\/300) Validating (Markov)\r[#---------]  13% ( 40\/300) Validating (Markov)\r[#---------]  14% ( 41\/300) Validating (Markov)\r[#---------]  14% ( 42\/300) Validating (Markov)\r[#---------]  14% ( 43\/300) Validating (Markov)\r[#---------]  15% ( 44\/300) Validating (Markov)\r[##--------]  15% ( 45\/300) Validating (Markov)\r[##--------]  15% ( 46\/300) Validating (Markov)\r[##--------]  16% ( 47\/300) Validating (Markov)\r[##--------]  16% ( 48\/300) Validating (Markov)\r[##--------]  16% ( 49\/300) Validating (Markov)\r[##--------]  17% ( 50\/300) Validating (Markov)\r[##--------]  17% ( 51\/300) Validating (Markov)\r[##--------]  17% ( 52\/300) Validating (Markov)\r[##--------]  18% ( 53\/300) Validating (Markov)\r[##--------]  18% ( 54\/300) Validating (Markov)\r[##--------]  18% ( 55\/300) Validating (Markov)\r[##--------]  19% ( 56\/300) Validating (Markov)\r[##--------]  19% ( 57\/300) Validating (Markov)\r[##--------]  19% ( 58\/300) Validating (Markov)\r[##--------]  20% ( 59\/300) Validating (Markov)\r[##--------]  20% ( 60\/300) Validating (Markov)\r[##--------]  20% ( 61\/300) Validating (Markov)\r[##--------]  21% ( 62\/300) Validating (Markov)\r[##--------]  21% ( 63\/300) Validating (Markov)\r[##--------]  21% ( 64\/300) Validating (Markov)\r[##--------]  22% ( 65\/300) Validating (Markov)\r[##--------]  22% ( 66\/300) Validating (Markov)\r[##--------]  22% ( 67\/300) Validating (Markov)\r[##--------]  23% ( 68\/300) Validating (Markov)\r[##--------]  23% ( 69\/300) Validating (Markov)\r[##--------]  23% ( 70\/300) Validating (Markov)\r[##--------]  24% ( 71\/300) Validating (Markov)\r[##--------]  24% ( 72\/300) Validating (Markov)\r[##--------]  24% ( 73\/300) Validating (Markov)\r[##--------]  25% ( 74\/300) Validating (Markov)\r[###-------]  25% ( 75\/300) Validating (Markov)\r[###-------]  25% ( 76\/300) Validating (Markov)\r[###-------]  26% ( 77\/300) Validating (Markov)\r[###-------]  26% ( 78\/300) Validating (Markov)\r[###-------]  26% ( 79\/300) Validating (Markov)\r[###-------]  27% ( 80\/300) Validating (Markov)\r[###-------]  27% ( 81\/300) Validating (Markov)\r[###-------]  27% ( 82\/300) Validating (Markov)\r[###-------]  28% ( 83\/300) Validating (Markov)\r[###-------]  28% ( 84\/300) Validating (Markov)\r[###-------]  28% ( 85\/300) Validating (Markov)\r[###-------]  29% ( 86\/300) Validating (Markov)\r[###-------]  29% ( 87\/300) Validating (Markov)\r[###-------]  29% ( 88\/300) Validating (Markov)\r[###-------]  30% ( 89\/300) Validating (Markov)\r[###-------]  30% ( 90\/300) Validating (Markov)\r[###-------]  30% ( 91\/300) Validating (Markov)\r[###-------]  31% ( 92\/300) Validating (Markov)\r[###-------]  31% ( 93\/300) Validating (Markov)\r[###-------]  31% ( 94\/300) Validating (Markov)\r[###-------]  32% ( 95\/300) Validating (Markov)\r[###-------]  32% ( 96\/300) Validating (Markov)\r[###-------]  32% ( 97\/300) Validating (Markov)\r[###-------]  33% ( 98\/300) Validating (Markov)\r[###-------]  33% ( 99\/300) Validating (Markov)\r[###-------]  33% (100\/300) Validating (Markov)\r[###-------]  34% (101\/300) Validating (Markov)\r[###-------]  34% (102\/300) Validating (Markov)\r[###-------]  34% (103\/300) Validating (Markov)\r[###-------]  35% (104\/300) Validating (Markov)\r[####------]  35% (105\/300) Validating (Markov)\r[####------]  35% (106\/300) Validating (Markov)\r[####------]  36% (107\/300) Validating (Markov)\r[####------]  36% (108\/300) Validating (Markov)\r[####------]  36% (109\/300) Validating (Markov)\r[####------]  37% (110\/300) Validating (Markov)\r[####------]  37% (111\/300) Validating (Markov)\r[####------]  37% (112\/300) Validating (Markov)\r[####------]  38% (113\/300) Validating (Markov)\r[####------]  38% (114\/300) Validating (Markov)\r[####------]  38% (115\/300) Validating (Markov)\r[####------]  39% (116\/300) Validating (Markov)\r[####------]  39% (117\/300) Validating (Markov)\r[####------]  39% (118\/300) Validating (Markov)\r[####------]  40% (119\/300) Validating (Markov)\r[####------]  40% (120\/300) Validating (Markov)\r[####------]  40% (121\/300) Validating (Markov)\r[####------]  41% (122\/300) Validating (Markov)\r[####------]  41% (123\/300) Validating (Markov)\r[####------]  41% (124\/300) Validating (Markov)\r[####------]  42% (125\/300) Validating (Markov)\r[####------]  42% (126\/300) Validating (Markov)\r[####------]  42% (127\/300) Validating (Markov)\r[####------]  43% (128\/300) Validating (Markov)\r[####------]  43% (129\/300) Validating (Markov)\r[####------]  43% (130\/300) Validating (Markov)\r[####------]  44% (131\/300) Validating (Markov)\r[####------]  44% (132\/300) Validating (Markov)\r[####------]  44% (133\/300) Validating (Markov)\r[####------]  45% (134\/300) Validating (Markov)\r[#####-----]  45% (135\/300) Validating (Markov)\r[#####-----]  45% (136\/300) Validating (Markov)\r[#####-----]  46% (137\/300) Validating (Markov)\r[#####-----]  46% (138\/300) Validating (Markov)\r[#####-----]  46% (139\/300) Validating (Markov)\r[#####-----]  47% (140\/300) Validating (Markov)\r[#####-----]  47% (141\/300) Validating (Markov)\r[#####-----]  47% (142\/300) Validating (Markov)\r[#####-----]  48% (143\/300) Validating (Markov)\r[#####-----]  48% (144\/300) Validating (Markov)\r[#####-----]  48% (145\/300) Validating (Markov)\r[#####-----]  49% (146\/300) Validating (Markov)\r[#####-----]  49% (147\/300) Validating (Markov)\r[#####-----]  49% (148\/300) Validating (Markov)\r[#####-----]  50% (149\/300) Validating (Markov)\r[#####-----]  50% (150\/300) Validating (Markov)\r[#####-----]  50% (151\/300) Validating (Markov)\r[#####-----]  51% (152\/300) Validating (Markov)\r[#####-----]  51% (153\/300) Validating (Markov)\r[#####-----]  51% (154\/300) Validating (Markov)\r[#####-----]  52% (155\/300) Validating (Markov)\r[#####-----]  52% (156\/300) Validating (Markov)\r[#####-----]  52% (157\/300) Validating (Markov)\r[#####-----]  53% (158\/300) Validating (Markov)\r[#####-----]  53% (159\/300) Validating (Markov)\r[#####-----]  53% (160\/300) Validating (Markov)\r[#####-----]  54% (161\/300) Validating (Markov)\r[#####-----]  54% (162\/300) Validating (Markov)\r[#####-----]  54% (163\/300) Validating (Markov)\r[#####-----]  55% (164\/300) Validating (Markov)\r[######----]  55% (165\/300) Validating (Markov)\r[######----]  55% (166\/300) Validating (Markov)\r[######----]  56% (167\/300) Validating (Markov)\r[######----]  56% (168\/300) Validating (Markov)\r[######----]  56% (169\/300) Validating (Markov)\r[######----]  57% (170\/300) Validating (Markov)\r[######----]  57% (171\/300) Validating (Markov)\r[######----]  57% (172\/300) Validating (Markov)\r[######----]  58% (173\/300) Validating (Markov)\r[######----]  58% (174\/300) Validating (Markov)\r[######----]  58% (175\/300) Validating (Markov)\r[######----]  59% (176\/300) Validating (Markov)\r[######----]  59% (177\/300) Validating (Markov)\r[######----]  59% (178\/300) Validating (Markov)\r[######----]  60% (179\/300) Validating (Markov)\r[######----]  60% (180\/300) Validating (Markov)\r[######----]  60% (181\/300) Validating (Markov)\r[######----]  61% (182\/300) Validating (Markov)\r[######----]  61% (183\/300) Validating (Markov)\r[######----]  61% (184\/300) Validating (Markov)\r[######----]  62% (185\/300) Validating (Markov)\r[######----]  62% (186\/300) Validating (Markov)\r[######----]  62% (187\/300) Validating (Markov)\r[######----]  63% (188\/300) Validating (Markov)\r[######----]  63% (189\/300) Validating (Markov)\r[######----]  63% (190\/300) Validating (Markov)\r[######----]  64% (191\/300) Validating (Markov)\r[######----]  64% (192\/300) Validating (Markov)\r[######----]  64% (193\/300) Validating (Markov)\r[######----]  65% (194\/300) Validating (Markov)\r[#######---]  65% (195\/300) Validating (Markov)\r[#######---]  65% (196\/300) Validating (Markov)\r[#######---]  66% (197\/300) Validating (Markov)\r[#######---]  66% (198\/300) Validating (Markov)\r[#######---]  66% (199\/300) Validating (Markov)\r[#######---]  67% (200\/300) Validating (Markov)\r[#######---]  67% (201\/300) Validating (Markov)\r[#######---]  67% (202\/300) Validating (Markov)\r[#######---]  68% (203\/300) Validating (Markov)\r[#######---]  68% (204\/300) Validating (Markov)\r[#######---]  68% (205\/300) Validating (Markov)\r[#######---]  69% (206\/300) Validating (Markov)\r[#######---]  69% (207\/300) Validating (Markov)\r[#######---]  69% (208\/300) Validating (Markov)\r[#######---]  70% (209\/300) Validating (Markov)\r[#######---]  70% (210\/300) Validating (Markov)\r[#######---]  70% (211\/300) Validating (Markov)\r[#######---]  71% (212\/300) Validating (Markov)\r[#######---]  71% (213\/300) Validating (Markov)\r[#######---]  71% (214\/300) Validating (Markov)\r[#######---]  72% (215\/300) Validating (Markov)\r[#######---]  72% (216\/300) Validating (Markov)\r[#######---]  72% (217\/300) Validating (Markov)\r[#######---]  73% (218\/300) Validating (Markov)\r[#######---]  73% (219\/300) Validating (Markov)\r[#######---]  73% (220\/300) Validating (Markov)\r[#######---]  74% (221\/300) Validating (Markov)\r[#######---]  74% (222\/300) Validating (Markov)\r[#######---]  74% (223\/300) Validating (Markov)\r[#######---]  75% (224\/300) Validating (Markov)\r[########--]  75% (225\/300) Validating (Markov)\r[########--]  75% (226\/300) Validating (Markov)\r[########--]  76% (227\/300) Validating (Markov)\r[########--]  76% (228\/300) Validating (Markov)\r[########--]  76% (229\/300) Validating (Markov)\r[########--]  77% (230\/300) Validating (Markov)\r[########--]  77% (231\/300) Validating (Markov)\r[########--]  77% (232\/300) Validating (Markov)\r[########--]  78% (233\/300) Validating (Markov)\r[########--]  78% (234\/300) Validating (Markov)\r[########--]  78% (235\/300) Validating (Markov)\r[########--]  79% (236\/300) Validating (Markov)\r[########--]  79% (237\/300) Validating (Markov)\r[########--]  79% (238\/300) Validating (Markov)\r[########--]  80% (239\/300) Validating (Markov)\r[########--]  80% (240\/300) Validating (Markov)\r[########--]  80% (241\/300) Validating (Markov)\r[########--]  81% (242\/300) Validating (Markov)\r[########--]  81% (243\/300) Validating (Markov)\r[########--]  81% (244\/300) Validating (Markov)\r[########--]  82% (245\/300) Validating (Markov)\r[########--]  82% (246\/300) Validating (Markov)\r[########--]  82% (247\/300) Validating (Markov)\r[########--]  83% (248\/300) Validating (Markov)\r[########--]  83% (249\/300) Validating (Markov)\r[########--]  83% (250\/300) Validating (Markov)\r[########--]  84% (251\/300) Validating (Markov)\r[########--]  84% (252\/300) Validating (Markov)\r[########--]  84% (253\/300) Validating (Markov)\r[########--]  85% (254\/300) Validating (Markov)\r[#########-]  85% (255\/300) Validating (Markov)\r[#########-]  85% (256\/300) Validating (Markov)\r[#########-]  86% (257\/300) Validating (Markov)\r[#########-]  86% (258\/300) Validating (Markov)\r[#########-]  86% (259\/300) Validating (Markov)\r[#########-]  87% (260\/300) Validating (Markov)\r[#########-]  87% (261\/300) Validating (Markov)\r[#########-]  87% (262\/300) Validating (Markov)\r[#########-]  88% (263\/300) Validating (Markov)\r[#########-]  88% (264\/300) Validating (Markov)\r[#########-]  88% (265\/300) Validating (Markov)\r[#########-]  89% (266\/300) Validating (Markov)\r[#########-]  89% (267\/300) Validating (Markov)\r[#########-]  89% (268\/300) Validating (Markov)\r[#########-]  90% (269\/300) Validating (Markov)\r[#########-]  90% (270\/300) Validating (Markov)\r[#########-]  90% (271\/300) Validating (Markov)\r[#########-]  91% (272\/300) Validating (Markov)\r[#########-]  91% (273\/300) Validating (Markov)\r[#########-]  91% (274\/300) Validating (Markov)\r[#########-]  92% (275\/300) Validating (Markov)\r[#########-]  92% (276\/300) Validating (Markov)\r[#########-]  92% (277\/300) Validating (Markov)\r[#########-]  93% (278\/300) Validating (Markov)\r[#########-]  93% (279\/300) Validating (Markov)\r[#########-]  93% (280\/300) Validating (Markov)\r[#########-]  94% (281\/300) Validating (Markov)\r[#########-]  94% (282\/300) Validating (Markov)\r[#########-]  94% (283\/300) Validating (Markov)\r[#########-]  95% (284\/300) Validating (Markov)\r[##########]  95% (285\/300) Validating (Markov)\r[##########]  95% (286\/300) Validating (Markov)\r[##########]  96% (287\/300) Validating (Markov)\r[##########]  96% (288\/300) Validating (Markov)\r[##########]  96% (289\/300) Validating (Markov)\r[##########]  97% (290\/300) Validating (Markov)\r[##########]  97% (291\/300) Validating (Markov)\r[##########]  97% (292\/300) Validating (Markov)\r[##########]  98% (293\/300) Validating (Markov)\r[##########]  98% (294\/300) Validating (Markov)\r[##########]  98% (295\/300) Validating (Markov)\r[##########]  99% (296\/300) Validating (Markov)\r[##########]  99% (297\/300) Validating (Markov)\r[##########]  99% (298\/300) Validating (Markov)\r[##########] 100% (299\/300) Validating (Markov)\r[##########] 100% (300\/300) Validating (Markov)\n","truncated":false}}
%---
%[output:0b53022d]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]  === Markov baseline results (300 generated) ===\n","truncated":false}}
%---
%[output:7e1d7e8d]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]    Validity:   27\/300  (9.0%)\n","truncated":false}}
%---
%[output:8e5ede41]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]    Diversity: 16\/27  (59.3%)\n","truncated":false}}
%---
%[output:3d29fb52]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]    Novelty:    27\/27  (100.0%)\n","truncated":false}}
%---
%[output:19a51421]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]    (production targets: validity>90%  diversity>85%  novelty>60%)\n","truncated":false}}
%---
%[output:53b1f983]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]  Sample Markov SMILES (first 5):\n","truncated":false}}
%---
%[output:20045b39]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]    [ 1] C(O-CNC(O)NC)C(CCN(C21)CO)CCC[NCCCC@H](=O)CC[CCCCCCCCC@H](=O)(C(C(C1N(C(OC)CCCC)=OCC)CCNCCC(=O)))2\n[16:34:28][INFO]    [ 2] CCCC(C)CCCNCC(C)C[CNCCCCC@H](C(OCN)(O)[NC@H](=OCCC(C[CCCCCC@H]2CN1CCCCCN)C(C(CC)C(=O)CCC(C()))))12C\n[16:34:28][INFO]    [ 3] C(C(=OCC2)C)CCC1OCCCC(CC(=C(NCC(CC(C1CC(CCCCC(=O)CO)CCCCO)[C@@@@@H](N(N)CCCNCC)CCC[CCC@]2CCC()))))C\n[16:34:28][INFO]    [ 4] CO\n[16:34:28][INFO]    [ 5] C[NCCCCCCCCC@H]1CN1\n","truncated":false}}
%---
%[output:46bbeb36]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]  First 5 valid Markov SMILES:\n","truncated":false}}
%---
%[output:5aa3bc5c]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]    [ 1] CO\n[16:34:28][INFO]    [ 2] CNCCCC\n[16:34:28][INFO]    [ 3] C=O\n[16:34:28][INFO]    [ 4] C(=O)CC(OCCCO)CCCCC(CO)C(CNCCCC)CCCCO\n[16:34:28][INFO]    [ 5] C(=O)COCC(=O)O\n","truncated":false}}
%---
%[output:740c2668]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]  --- R05 | Section 5: Limits of the Markov Chain -- Motivation for LSTM  [Research L4] ---\n","truncated":false}}
%---
%[output:3ace98d1]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]  Markov failure analysis (273 invalid \/ 300 generated):\n","truncated":false}}
%---
%[output:2465137b]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]    Parenthesis mismatch '()':  9 \/ 273  (3%)\n","truncated":false}}
%---
%[output:5d1f7bff]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]    Square bracket mismatch '[]':     6 \/ 273  (2%)\n","truncated":false}}
%---
%[output:83b570aa]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]    Ring-closure digit mismatch:  17 \/ 273  (6%)\n","truncated":false}}
%---
%[output:74d3166e]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]    Other (valence\/atom\/invalid): 241 \/ 273  (88%)\n","truncated":false}}
%---
%[output:274c5d0d]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]  Next step: build the LSTM character language model in Sections 6-8.\n","truncated":false}}
%---
%[output:86e80e95]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]  --- R05 | Section 6: Encode, Pad, and Split  [Research L4] ---\n","truncated":false}}
%---
%[output:2f3f4954]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]  Sequence matrix: 500 x 99  (vocabulary=37)\n","truncated":false}}
%---
%[output:8455a263]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]  Split: 400 train \/ 100 validation\n","truncated":false}}
%---
%[output:3b70d470]
%   data: {"dataType":"text","outputData":{"text":"[16:34:28][INFO]  --- R05 | Section 7: Define and Train Character-Level LSTM  [Research L4] ---\n","truncated":false}}
%---
%[output:7e50057f]
%   data: {"dataType":"text","outputData":{"text":"[16:34:30][INFO]  Network: Embed(37->16) + LSTM(128) + FC -> softmax  |  parameters: 79621\n","truncated":false}}
%---
%[output:0efb7c30]
%   data: {"dataType":"text","outputData":{"text":"[16:34:30][INFO]  Training-token-to-parameter ratio: 4.39  (>1 => overparameterized)\n","truncated":false}}
%---
%[output:4a7f9df5]
%   data: {"dataType":"text","outputData":{"text":"[16:34:33][INFO]  Epoch   1\/150  train=3.4883  val=3.1569\n[16:34:37][INFO]  Epoch  10\/150  train=2.6523  val=2.6592\n[16:34:42][INFO]  Epoch  20\/150  train=2.6141  val=2.6346\n[16:34:47][INFO]  Epoch  30\/150  train=2.6089  val=2.6267\n[16:34:52][INFO]  Epoch  40\/150  train=2.6055  val=2.6201\n[16:34:56][INFO]  Epoch  50\/150  train=2.5971  val=2.6182\n[16:35:01][INFO]  Epoch  60\/150  train=2.5970  val=2.6155\n[16:35:06][INFO]  Epoch  70\/150  train=2.5932  val=2.6101\n[16:35:11][INFO]  Epoch  80\/150  train=2.5960  val=2.6174\n[16:35:16][INFO]  Epoch  90\/150  train=2.5968  val=2.6149\n[16:35:20][INFO]  Epoch 100\/150  train=2.5947  val=2.6161\n[16:35:25][INFO]  Epoch 110\/150  train=2.5913  val=2.6131\n[16:35:30][INFO]  Epoch 120\/150  train=2.5963  val=2.6128\n[16:35:34][INFO]  Epoch 130\/150  train=2.5929  val=2.6152\n[16:35:39][INFO]  Epoch 140\/150  train=2.5956  val=2.6149\n[16:35:43][INFO]  Epoch 150\/150  train=2.5966  val=2.6132\n","truncated":false}}
%---
%[output:9d144296]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aey9T6hdWX7f+61EQRL48drw9GSBTK1SYnAPMjS6g0TeRdwDD0NDSMtN1y7igTPSJA0dPKjTpA3O0yQZBBIsqN1NIgjpHueFBOq0CeT1zDM7pFGtQnq0wIRueAaXyYV697N3\/XSXzt37\/Ln33HPO3ud7S9+z1vr9fuvP\/qx1zv7VvldXf+0Lf5mACZiACZiACZjAyAj8NfnLBEzABEzABExgQwIO3zcBJzD73gHPbwImYAImYAImsDEBJzAbI3MHEzABE9g\/Aa\/ABI6dgBOYYz8Bvn4TMAETMAETGCEBJzAj3DQv2QT2T8ArMAETMIH9EnACs1\/+nt0ETMAETMAETOASBJzAXAKau+yfgFdgAiZgAiZw3AScwBz3\/vvqTcAETMAETGCUBJzAXGrb3MkETMAETMAETGCfBJzA7JO+5zYBEzABEzCBYyKwxWsdZQLz4MEDlSp5YC\/bU6tf5\/UNjT1kD7b4F7XMF7HEUKcc0ir\/tvsNjbeJfd01rxu3ydybxO57\/qG1bmNd2xhjaH2b2ne5lqG5huybXssu4jdZ6yaxm6z9usbdZA2Xib3sust+ZX3dNVymz7pjL4sbXQIDqBcvXqgUtmUXuUvfIa1lF9fN9ZZ7EXXszB9tyr42toilXmrIXsZEfZPY6ONyNYGxcB3LOlcTP+4I9jE+K\/pI4O+zb2DbWughrWVrF7WFgXbJZVQJDGD6Djc2fFtg7yEOmID3+IA3Z4tL4\/28xeH2PtQur2eXc+0drBdwLQQuc4Yu02cbix9VArPsghcBcrMLRb9oR1naqZf2qEeJPxS2KEs79T572CiJQVGnRNg2EX1KRV9sUacs29RL4b+K4B7jleNgL9vL6sQyRhlDG3tpW2yHj1jqlIh6iHYobJRhixJbn\/CX9mhTlipjLlMvx6JejkE7tI59KIYxSl\/UsZcq7dTDRx1FO0psKNpRYkO0KUv12cJf+qiHwr9Y4sdGiaiHaIfCRhm2KLH1CT92SkQdUUfUEfVS2ELYqbflWYUydNYc\/BMxUUYg7ahTlu3FOm1EXIh2qdJOvc+3aCcGW4h2qbD3lWUc9YiJepRhjzLslCjslLRDtENhizLsfWXEUIafeqnSTj18Zb20YV+liKcsY2mXCl9pox72xRJfqUX\/UJs++Moy6mEv22FbLBdj8G9bk0lgSjCA42YXoo0\/2lGGHR\/1sNOOepT4sVOGLUps+GhHGXV81EthIw5RD1+0sS0KXyn80S9KbGXMYh1\/xEaJbTFu03Y51jbGu8z89Il1UEesJWyUtPvspQ\/\/OqJPqRi77IutT2UMdWLKsahj6\/OtstNnUYwXiv5lTPiijBjaxFEi6viol8KGr7RRDzu+y4j+jBOi3TcOfuyUiDoinnaIdp8df\/jwLwofMYg6oo6oE0+9VNjxlcJ+mTj60Lcca1mdWPqEInbRjh\/bkD98lMSWwkY\/ytJOHRu+RWHHXwobcdjKknqp0h91\/PSnHaLdZ8cfPvylsOMPhS\/aURKHj3aUi3XaKGIp+0R\/7MSGaPfZ8YePeqmw0y+ErYyhji3865b0oS+ijqgj6ovjYMdGiahfpyaTwJQwl4EjLlSC7esTcZRl7GK9r28ZQ\/9SpW+xL+0+lX2iXo5JPezLSuJKLYvd1BfrZvxN+15HPOsZGpc1lhqKW2Zf1Z\/5+7RszEUf\/Zkn7LSpU\/bZ8S3RoIuxQoNBXzoiLsovzW0RNsrWcIWXq14j\/YemZ32lhuKwL46z2CYGrTPeUF\/6L6ocj\/qi\/7JtxipVjrPJ+srYcjzq5ZjXXS\/XsTgXaym16F+nvUn\/vljW1yfmxk4f6og2ZZ9KH31CfbHYwh8ltk1VzknfxTa2fWoyCcw6ENlINiC0rM8mscvGwRfzlSX2q6ocL+qMSZ31U6ekTR1RXxT2y4rxF\/syfp99Ma5sl33oS7v0b7vO+Ivqm4MY1oOPknZZp42wXZcYn7lROceQvYxZp864jBVa1SfiypI+m45Dn1ViDsZFq2I38TPuojbpvxjL+srxFv2XaZfjRZ1xqDMfdUra1NcV8Ytat+9Q3OJ4tIdid2lnHYvaZP7gG2Ms67tJbDkOY9MXlfahOnH0CQ3Fhb8sh2LHah9VAsNGsHmLsLHhW7Tvqs38m8y1afy6Y19m3Mv0WXc9F+KuaLjOtV7n2Fe57FgX5xtFO0psKNpXmeuyfTede934iOP6ULQvu85l\/a5z7GXzbuK7rjVedtxl\/Zb5Nrnmbcce2rpiPZxvFO2+617m64tftF21\/+J4h9AeVQIDsNhkNiOEDV+fiAk7cbRD2KmXJXXUF9tnpz+x+BB1bGixjQ0Rg+8qYgzGKoUtxqSOj3LRhj1U+iOur4z4siSO\/qUt6tjxbyL60J+yr9+QnVh89EW0l6mMJR5hG+qDbzEmbNjRUN917ItjMR42+lLSDtFeZse3qOhLGf3LGGz4QkM+7Iux9MHW58OG8BMXoo19lYiLPpS0h\/rgIwYNxYS9jCUeYQv\/ZUr6M07oMmOUfRbHY1xsEUN90RY+yvATg7ChRTs+bPiWiRhiS2GjD2Vpp44N36Kw4y+FbTFuqE1s9B2KCXsZG32whb8ssUcMZfiG7PhL32K7HAPfkMox6EObWErapbD1+bAtitiyL3Vsi3HX0WYe5kPXMX455ugSGBYPoFLYQtijDkDa6MGDB62ZeghD1Clpl8JWKnyljXrYo8SGFtvYUGmP+rrlYn\/aocUxsPfZsIdKP7ayHXXsfVrmD19ZMkbZpr5oW9Wmz5Doi\/BHST1U2qiXipihkthFH7ZS4ccW9WVlGUe9VNlvU3vZl\/qy\/vhRGUMdW4g2WmxjQ2GnpF0KG1q00cbep9JHPdQXW9rKOOqlj3ppo14Kf5+IKe3L2vhKRT9s1KOkHuqzlT78obBHiT3qUZY26qXKmCF7xERJXFmnHQo7ZdiixDakiImyjMNWtvvqxCB8UVIPlTbqpSKmryzjqEcM9VJhpww7dRTtKLGtUsRSlrG0S63jIz7iqJcKe19JXNijHuWiva\/dF7toi37bLEeZwGwTgMcyARMwARMwARNYRuAwfZNOYNbJAHlKgw5ze7wqE7gagXXeA1ebwb1NwARMYD8EJp3AgJTkBA19kGNHxBBvmYAJmIAJHBYBr8YE+ghMPoEhOUF9CQr2PiiLtlevXskyA58BnwGfAZ+BMZ6BxXvaVNqTTmD6kpZy41b5ieWwfvvb39ajR48sM\/AZOMoz4Pe+P\/\/GfQa+8Y1vtP8Tzj1tSpp0ArONjSKB+clPfqKnT5\/q+fPnlhlsdAaePHnSHkOfH793Lvv54TPks3PZs0M\/zg\/3sPaDaGIvk05g+BYRT1kQ9dg72tSxUUfUsQ3p4cOHOjk5scxgozPAueFMUV72\/Ljfcb\/vODs+Q8d9Bq7yGRDnhzM0NU06gWGzSEwQ9VDZpo7CN1TmLL3\/vvThh0MRtpuACZiACZiACeyKwOQTmG2CnM+l+XybI45hLK\/xKgR+5Vd+Rd\/61rdEeZVx3Pd4CXB2fIaOd\/995cMEnMAMs3nLk1LXzLkr\/WoC6xDg5vPBBx+sE+oYE+gl4DPUi8VGE9DBJzDeIxMwARMwARMwARNYJOAEZpGI2yZgAiZgAiYwfgKTvwInMJPfYl+gCZiACZiACUyPgBOY6e2pr8gETMAE9k\/AKzCBaybgBOaaAXt4EzABE5gyAX7Zp7X7f2Jhymdq3WtzArMuKceZgAmMiYDXugMCJC7+p1b2888MTPWfB9jk2DqB2YBWSl1wzl3pVxMwARM4ZgIkMPyaev9TGbv95w6m\/M8DbPJ+cgKzCS3HmsC6BBxnAkdEgF9Xf5Vfd7+vvo8fP9ai1l0L\/daN3XYcvI\/oeA1eqhOYQTR2mIAJmIAJTJkA\/4wM4hopEfV1tEnsOuM5ZnMCTmA2ZzaGHl6jCZiACZjAJQk8ePCg7RklDeqIOoo6ZQi7tTsCTmB2x9ozmYAJmIAJjIQASUk8ZYk6beqLl4Ad9fkWY93eHoHrSWC2tz6PZAImYAImMCICH34oHbLWRUlCErHUSU5Q2Fzun4ATmP3vgVdgAiZgApMh0DRS00hNIzWN1DRS00hNIzWN1DRS00hNIzWN1DRS00hNIzWN1DRS00hNIzWN1DRS00hNIzWN1DRS00hNIzWN1DRS00hNIzWN1DRS00hNIzWN1DRS00hNIzXN5TCTuJDEoMuNsH4vR65PwAnM+qwcaQImYAImsILAxx9Lh6wVy+91k7iQxKDeABv3QsAJzAbYU+qCc+5Kv5qACZjAtAhc\/WrqWqprqa6lupbqWqprqa6lupbqWqprqa6lupbqWqprqa6lupbqWqprqa6lupbqWqprqa6lupbqWqprqa6lupbqWqprqa6lupbqWqprqa6lupbqWqprqa6luu6\/PhKU0rPYxoctFO2yXKzTtq6XwOQTGDJmtAzjKv+yvvaZgAmYgAmYgAnsnsCkExgSk8iYqffhHbL3xdpmAiZwvQQ8ugmYgAmsS2DSCcy6EBxnAiZgAiZgAiYwLgKTTmB4+jKu7fBq90vAs5uACZiACYyFwKQTGDaBbxGhvmRmyE4\/ywRMwARMYNoEuAf0XeEqe5+\/z1aOXfrLehnj+mYEJp\/AkLigqx4Y\/tXVlDq4P\/3pqU5Pty+PaaY+Az4DYzoD3SfieF\/77g3cK7Avu6pV\/mV98V21P2OgobPC\/SpE3FQ16QSGg7hq4yImyqF4\/uXRH\/7wR637z\/7sz\/Ty5UvLDFaeAT5EXr9+vTLO58nvp6EzcMhniLPdfihO9IX7Alq8vNJGHZUxtFHYor5Y4scWoo2iTUl7SD\/72c96P1uePXumR48eteLeNdR\/7PYigRn7pWy+frJgRM8oqffp6dOnOjl52Lp+\/dd\/Xffu3bPMYOUZuHv3ru7cubMyzufJ76ehM3DIZ+grX\/lK+5n41kvTSE0jNY3UNFLTSE0jNY3UNG+FXmg0jdQ0UtNITSM1jdQ0UtNITSM1zYUuFwxNIzWN1DRS00hNIzWN1DRS01wI57M\/EgVK2gRFnTZ1bIvCjh+Fr7RRxx7+KLEh\/NhCtLGjPhv2UkOfLXVd6\/nz562ePHlSdplUfdIJDAeAA4Gox87Rjvq65cOHD3X\/\/v02\/MaNG7p165ZlBivPwO3bt3Xz5s2VcT5Pfj8NnYFDP0Na\/Fr1DyEtxpftVX3xl\/F9dWKWqa9Pj417BvcK1ON+21S0LtuvGGLt6tCZSSmd\/Q\/3SSvuXWsPOLLASScw7AWHCVEPrWpHnEsTMAETMIENCZz937+Wadlwy\/qFb1l\/fBE3VBKzhkhcuFegNcLfhFy235sBXFmbwOQTmLVJONAETMAExkngsFa96h9CWrbaVX3xL+uPj5hlImZBJCmReIQrbNjDtlj2xfTZ6Bd26qGwMQeiHT6Xqwk4gVnNyBEmYAImYAITJ9CXPGALcfnUyzLq2BFtRD1EO4SNepRRp41oJu3lEgAAEABJREFUo6E6PuucgBOYcxYra+++24Xk3JV+NQETkGQIJmACJrAHAk5g9gDdU5qACZiACZiACVyNgBOYq\/Fz7\/0T8ApMwAT2TIDfVWO90q4Y7Hm7D2Z6JzAHsxVeiAmYgAmMiwC\/WoK\/pssvS4tfnOay+wVy18kB3nCH\/7hOzHZX6wTmqjzd3wRMwASOlAA3UH7JZ\/zSNJfdL4\/bBQe4H+mxe3PZTmDeoHDFBEzABExgUwIkMScn3S9Nc7k7DnDfdK8OLf6q63ECc1WC7m8CJmACJmACJrBzAk5gNkCeUhf82Wdd6VcTMAETMIGxEvC6x07ACczYd9DrNwETMAETMIEjJOAE5gg33ZdsAiawfwJegQmYwNUIOIG5Gj\/3NgETMAETMAET2AMBJzB7gO4pTWD\/BLwCEzABExg3AScw494\/r94ETMAETMAEjpKAE5ij3Pb9X7RXYAImYAImYAJXIeAEZgN6KXXBOXelX03ABEzABEzABPZD4EgTmP3A9qwmYAImYAImYALbITD5BObBgwdCQ7jwoSG\/7SZgAiZgAiZgAl8SOKBi0gkMicmLFy+EqC9yx4YPUV\/0u20CJmACJmACJnCYBCadwBwmcq\/KBEzABEzgkgTczQTeEJh0AsOTlTdX2lNZ5e\/pYpMJmIAJmIAJmMABEJh0AgNfvjWEhpIVfGjIzxiLynnR4rYJmMBREPBFmoAJHAyByScwJCaIJKWPOj405I8+r169Ukpd6\/T0VJYZ+Az4DPgM+Awc4hngfhXq7lrTfJ10ArMqKVnlL7f88ePHevTo0RvTy5cvZZnBqjPAh8jr16+3dVY8zhG+73yG\/Dmz6nNm0f\/s2bP2fsU9i3vXmxvXxCqTTmC2uVdPnz7V06f\/VzvkjRs3dO\/ePcsMVp6Bu3fv6s6dOyvjfJ78fho6Az5DPhtDZ2PIXte1nj9\/3urJkyftfWuKL5NOYOJbQzxpoR4bSJs6NuqIOrYhPXz4UA8fnrxx37p1S0cnX\/PGe3779m3dvHlz434+W35\/xRnwGfJZiLOwbplS0snJSSvuXW9uXBOrTDqBYa9ITBD1UNmmjsLn0gRMwARMwARM4PAJjCmBOXyaXqEJmIAJmIAJmMBOCDiB2QDz2VO5NjrntvCLCZiACZiACYyAwDSX6ARmmvvqqzIBEzABEzCBSRNwAjPp7fXFmYAJmMD+CXgFJnAdBJzAXAdVj2kCJmACJmACJnCtBJzAXCteD24CJrB\/Al6BCZjAFAk4gZnirvqaTMAETMAETGDiBJzATHyDfXn7J+AVmIAJmIAJbJ+AE5gNmfqvUm8IzOEmYAImYAImcA0EnMBcA9TDGtKrMQETMAETMIHpEXACM7099RWZgAmYgAmYwOQJXHsCM3mCvkATMAETMAETMIGdE3ACs3PkntAETMAETMAEVhJwwAoCTmBWALLbBEzABEzABEzg8Ag4gTm8PfGKTMAETGD\/BLwCEzhwAk5gNtwg\/zXqDYE53ARMwARMwASugYATmGuA6iFNwASuTMADmIAJmMBSApNPYB48eCA0RAEfGvLbbgImYAImYAImcHgEJp3AkJi8ePFCiPoifmz4EPVFv9tHTMCXbgImYAImcNAEJp3AHDR5L84ETMAETMAETODSBCadwPBkZRmZVf5lfa\/Z5+FNwARMwARMwASWEJh0AsN1860htK1kxX8LCaqWCZiACZiACeyXQH8Cs981bXV2EhdEEjM0MD5ihvzYX716JUQdnZ6eyjIDnwGfAZ8Bn4FDOwPcq0Lcr6aqSScwJCarNo6YVckLYzx+\/FiPHj3SD3\/4I5r6xS9+rpcvX1pmsPQM8CHy+vXrpTE+R34fLTsDPkPjOh\/L9nJXvmfPnrX3K+5Z3Lvam9YEX0aVwJBsxB6U9bBtWjLGOskL4z59+lTPnz\/XyclDmvrKV35Z9+7ds8xg6Rm4e\/eu7ty5szTG58jvo2VnwGfI52PZ+ejz1XXd3q+4Zz158qS9Z03xZTQJTJlsRJ1y2aaQnBCDqEcs7bJOG4Wtr3z48OFZ8nKi+\/fvt+4bN27o1q1blhksPQO3b9\/WzZs3l8b4HPl9tOwMbHaGzHIZy2PxpZTa+9XJyYm4d2miX6NJYC7Ln8QFlf2jTVmqjHHdBEzABEzABEzgcAmMLoHhSQlJx+Ei9cpM4HgJ+MpNwARMYFcERpPAkLSUyUtZ3xUsz2MCJmACJmACJnAYBEaTwICLJIYSlXXau9K773Yz5dyVfj0kAl6LCZiACZjAsRAYVQLDU5fYmLIeNpcmYAImYAImYALHQWA0CQwJSzx1iTrlIW2T12ICJmACJmACJrAbAqNJYHaDw7OYgAmYgAmYgAnsmMClphtdAsNTl3gSc6krdicTMAETMAETMIHRExhNAkPSUiYvZX30u+ALMAETMAET2B8BzzxKAqNJYKBLEkOJyjrta1fO0ocfqvrxrJ3qs8\/awi8mYAImYAImYAJ7IDCqBIanLqV2yislqWlUzb8rf5mACZjAFgl4KBMwgUsQGE0CQ+LCU5dS2C5xze5iAiZgAiZgAiYwcgKjSWBGztnLN4HDJeCVmYAJmMAICTiBGeGmeckmYAImYAImcOwEnMAc+wnY\/\/V7BSZgAiZgAiawMYHRJDD87As\/81IK28ZXfJUOKbW9k7L8ZQImYAImYAImsD8Co0lgQETCUgrbleUBTMAETMAETMAERkfgoBOY8mnLUH1fxHPe18ye1wRMwARMwAT2T2DfKzjoBKZ82jJU3ynATz\/V\/JMvlNV9K0n+MgETMAETMAET2AuBg05gtkEkntwsG4uYZX77TMAETMAEDo2A13PsBCadwJCYxJMb6n2bPWTvi7XNBEzABEzABEzgMAhMOoFZBzEJzjpxjjEBEzCBkoDrJmAC+yUw6QTGycl+D5dnNwETMAETMIHrIjDpBAZofIsIbSuZSYlRpZy70q8msB8CntUETMAEjpvAaBIYkhC06XaRuKDL9C3nevXqlVDYTk9PZZmBz4DPgM+Az8ChnQHuVaG4Z02xHE0CQxKCSETQOpuxbtw6Yz1+\/Fg\/+epXld57R7Ua8fXy5Usdq3zd6+09HyKvX7\/2OfF75dJnwGdovfeaP5POOT179kyPHj1qxb2L+9UUNZoEJuCTxCCSExT26y6fPn2qhycnb6a5ceOG7t27Z5nB0jNw9+5d3blzZ2mMz5HfR8vOgM+Qz8ey89Hnq+taz58\/b\/XkyZM3962pVUaXwJC0PHjwQCQxiPbQpoSfGOoRRzvq65YPHz7U\/fv33wq\/deuWLDNYdgZu376tmzdv+pz4vXLpM+Az5M+YZZ8xfb6Ukk7O\/ocbce9668Y1ocZoEhiSDkQigmIPqGOP9mKJH5X2Ve0y9q36u++2zXfln+CVv0zABEzABMZHYEIrHk0CQ9KB+tgP2ftit2XLeVsjeRwTMAETMAETMIFNCYwmgeHCeNJSCptlAiZgAiYwGgJeqAlsjcBoEhgSF560lMK2NRIeyARMwARMwARMYDQERpPAHATRlNplJH3Wln4xARMYGQEv1wRMYDIEnMBMZit9ISZgAiZgAiZwPARGlcDwLaNSbFO0qV+76lr64gt9qI+vfSpPMEkCvigTMAETMIEtERhNAlP+7EtffUs8PIwJmIAJmIAJmMAICIwmgYFlPG2JEpu1AQGHmoAJmIAJmMBECIwmgSFpWXzygm0f+5BSN2vOXelXEzABEzABEzCB3RLYZQKz2yvzbCZgAiZgAiZgApMl4ARmslvrCzMBEzABE5gGAV9FHwEnMH1UbDMBEzABEzABEzhoAqNJYPj5F37mpRS2ndLNWXrnHX2S35O\/TMAETOBYCPg6TeAQCYwmgQEeCUspbJYJmIAJmIAJmMDxERhNAsOTl+PbHl+xCZiAZAYmYAImcJHAaBKYi0vfgyWldtKks28lScr57MV\/TMAETMAETMAEdk5gNAkM3zryU5idnw9PKMkQTMAETMAEDo\/AaBKYSF4oS10VaYx11XHc3wRMwARMwARMYHcERpPA8ASmT1dBRfISY1K\/yljX19cjm4AJmIAJmIAJLBIYTQLTl2D02RYv0G0TMAETMAETMIHpEViZwEzvks+viKcv5601aym1gfGDvG3DLyZgAiZgAiZgAjslcPAJDE9ZEFQoS10qAWGgQjHe2mN9+qk+rL9Q1lkK47+FJH+ZgAmYgAn0ErDxmgkcfAJDYoHgQFkK21UV45HILBvr1atXCkXc6empLDPwGfAZ8BnwGTikMxD3Ksq4X02xPPgEJqCTaER9W+WqpKWc5\/Hjx3r06FGrH\/7wR63rF7\/4uV6+fGmZweAZ4APk9evXg36fH79\/Vp2BS58hvy+P9n337Nmz9l7FPYt7V3vDmuDLaBIY2JNwLAr7LvT06VM9f\/681cnJw3bKr3zll3Xv3j3LDAbPwN27d3Xnzp1Bv8+P3z+rzoDPkM\/IqjOy6K\/rur1Xcc968uRJe7+a4stoEhgSF57CLOoqm8JYjIuoLxvr4cOHOjk5aXX\/\/v029MaNG7p165ZlBoNn4Pbt27p58+agf8Lnx9e8pfeFz5A\/Yzf9nEgptfcq7lncuzTRr9EkMNfFn8QFXdf4HtcETMAETMAETGD7BI4+gdk+Uo94EAS8CBMwARMwgUkTGE0Cw1MSvtWz99348EN93LyjWo3\/MUf5ywRMwARMwAT2Q2A0CUwkL5Sl9oNt5awOMAETMAETMAETuEYCo0lgeALTp2tk46FNwARMwARMwAR2SmD9yUaTwHBJ8eQl6pSWCZiACZiACZjA8REYTQJD8sITmNgi6tii7dIETMAETMAErkrA\/cdDYDQJzMEgfffddinvyv8QkvxlAiZgAiZgAnsi4ARmT+A9rQmYgAlcJGCLCZjAugScwKxLqifus896jDaZgAmYgAmYgAlcO4HRJDDlz7zwsy8I27UTWpwgpdaS5OylBeGXSRHwxZiACZjAWAiMJoEBKAlLKWw7V12r+fgLfaiPdz61JzQBEzABEzABE+gIjCqB4alLt2y\/TpOAr8oETMAETMAE1iMwqgRmvUtylAmYgAmYgAmYwNQJOIEpdthVEzABEzABEzCBcRBwAjOOffIqTcAETMAETOBQCexlXU5gLoE9pa5Tzl3pVxMwARMwARMwgd0ScAKzW96ezQRMwARMYNsEPN5REhhVAsNfod77Ls3nqt5\/R5\/o\/b0vxQswARMwARMwgWMlMKoEpvxr1GV92eYRh4Zi8KEh\/wV7Sq0pKctfJmACJiDJEEzABPZAYDQJDElGPIGJOuUyZvjpg6gvxmLDh6gv+t02ARMwARMwARM4TAKjSWAOE59XZQIHQMBLMAETMIEjJDC6BIYnJTwxWWev1o1bZ6y+mJz7rLaZgAmYgAmYgAlcN4HRJDAkI2XyUtavG9Jb46fUNvkZmJzb6rG\/+PpNwARMwARMYOcERpPAQIYkhhKVddrLNJTsMAY+tKw\/vkfLFgkAABAASURBVFevXilEO3R6eirLDHwGfAZ8BnwGDuUMxL2KMu5VUyxHlcCUicab+opdIY5EZSgMHxryh\/3x48d69OhRq7BRvnz5UpYZDJ0BPkBev37tM+L3yaXPgM+QP1+GPl+G7M+ePWvvVdyzuHdxr5qiRpPAlIlI1CmXbQr+ZckJ\/mX9S9\/Tp0\/1\/PnzVqX9r\/7qnu7ds8yg\/wzcvXtXd+7c8Rnxe+TSZ8BnqP+95c+cYS51Xbf3Ku5ZT548KW9Zb9XH3hhNAnNZ0CQpoRiDNnWSG+qIOrYhPXz4UCcnJ630xRd6L33Rht66dUuWGQydgdu3b+vmzZs+I36fXPoM+Az582Xo82XInlJq71Xcs7h3tTerCb6MLoFZJ9mIfSIpKVXayzox0V63PDsfbWjObeEXEzABEzCBjQg42ASuRmA0CQxJRpm8lPWrIXBvEzABEzABEzCBsREYTQIDWJIYSlTWae9afgKza+KezwS2S8CjmYAJjJvAqBIYnrqUGjd6r94ETMAETMAETOCyBEaTwJC48NSlFLbLXvhV+737bjdCzl3pVxPYjICjTcAETMAErkJgNAnMVS7SfU3ABEzABEzABKZFwAnMZfbz\/fc1++47qjTXZ59plF9etAmYgAmYgAmMmYATmMvsXkqX6eU+JmACJmACJmACWyKwpwRm89Xzsy\/8zEspbJuPtL0eSf4BGPnLBEzABEzABPZAYDQJDGxIWEph27dy3vcKPL8JmIAJmMDREPCFviEwmgSGJy9vVn1AlZwPaDFeigmYgAmYgAkcCYHRJDBHsh++TBMwARM4ZAJemwkcDIHRJDB86+hgnsJ8+Utg3lVWzvKXCZiACZiACZjAjgmMJoGJ5IWy1I55eToTMIF9EvDcJmACJvAlgdEkMDyB6dOX17HXIue9Tu\/JTcAETMAETODoCIwigeGJS+wMdRTtvZSzmfTFF\/p+Oiv3sgBPuicCntYETMAETOBACBx8AkOywpOX4EUdYQ+bSxMwARMwARMwgeMicNAJDEkKyUrflmDH3+fblS2lbqacu\/LaXz2BCZiACZiACZhAS+CgE5h2hVd8IclBQ8PgQ0P+ZfaUOm\/OXelXEzABEzABEzCB3RDYJIHZzYq2OAuJCU9qEPXFobHhQ9QX\/W6bgAmYgAmYgAkcJoFJJzCHidyrMgETMAETOC4CvtrrIHDQCcyyJyM8McG\/DMoq\/7K+6\/i+\/H12\/mV268ByjAmYgAmYgAlskcBBJzBcJ0kIycqisOO\/ihgjxqW+9ljzufTOO6q++778ZQImYAKHTsDrM4EpEjj4BAboJBeLwr6uSFLovxgfdnzUF\/1l+9WrVwqVduo\/\/empTk8tM\/AZ8BnwGfAZ2P8ZiHsVJfeoqWoUCcxV4JOYkKBcZQz6Pn78WI8ePWr1B\/\/u32FSpbMnMZI+\/\/xzvXz50jKDC2eAD5DXr19fsB\/XefF74yr77TPk87Pp+Xn27Fl7r+Kexb3r7DY1yT+TTmC2lbyw80+fPtXz589b\/c7v\/z6mN\/qf\/\/OXdO\/ePcsMLpyBu3fv6s6dOxfsPi9+v6x7BnyGfFbWPSsRV9d1e6\/invXkyRNN9WvSCQybRhIToo1oU\/Jkhjqijm1IDx8+1MnJSauUkpRSG5rU\/RKYW7duyTpMBvvcl9u3b+vmzZs+G35\/XPoM+Az5c2XTzzDuUXG\/4t6liX5NOoEhKSkVe4itrJftsK8sq6oNqTT330KSv0zABEzABExgtwQmncDsFuXQbLabgAmYgAmYgAlsm4ATmMsS\/c3fbHv+pn7sJzAtCb+YgAmYgAmYwBYJrBjKCcwKQHabgAmYgAmYgAkcHgEnMJfdk7qWvvhC300ftyPk3BZ+MQETMAETmAYBX8WBE3ACc+Ab5OWZgAmYgAmYgAlcJOAE5iITW0zABExg\/wS8AhMwgaUEnMAsxbPamVIXk3NX+tUETMAETMAETOD6CTiBuSLjlLoBcu5Kv5rARAj4MkzABEzgoAk4gTno7fHiTMAETMAETMAE+gg4gemjYtv+CXgFJmACJmACJrCEgBOYJXBWunLWx807+lTv+ZfZrYTlABMwARMwARPYHgEnMP0s17Om1MYlZX32mfxlAiZgAiZgAiawIwJOYK4KOqV2hHeV5S8TMAETMAETOG4Cu7t6JzBXZZ1SOwJPYdqKX0zABEzABEzABK6dgBOYqyJOqR3hx032z8G0JPxiAiZgAvsj4JmPh4ATmKvu9bvvtiP8pn6s+byt+sUETMAETMAETOCaCTiBuSrglN6M8OMfv6m6YgImcJQEfNEmYAK7IuAE5qqk67odoVaj3Mz9bST5ywRMwARMwASun8DkE5gHDx4I9aHEXqovZi1bXev96gvNVWk+l79MYG8EPLEJmIAJHAuBSScwJCcvXrwQor64qdhDi76N2h9\/rA8+6Hr420gdB7+agAmYgAmYwHUSmHQCc53gFseu687SNF15nK++ahMwARMwARPYDYFJJzA8XVkHI09n1o1dNl5Vdd6m6Uq\/moAJmIAJmIAJXA+BSSUw14No\/VH9baT1WTnSBEzABEzABK5C4CgSmG08YXn16pVCp6en6tM3v3na7kXTSD\/9aX9MXz\/bzMpnwGfAZ8BnYFtnIO5VlO1NafXLKCMmn8CsSl5W+WNXHz9+rEePHrX63ve+p5cvX\/bq61\/\/i7bLd77zea9\/qJ\/t\/TzHzoUPkNevX\/ssDLxfxr6\/u1i\/z9A0Pxuu8+w8e\/asvVdxz+Le1d6UJvgy6QRm3eRknX19+vSpnj9\/3qqua927d69Xv\/d7t\/SF3tEPf\/S\/9fqH+tnez3PsXO7evas7d+74LAy8X8a+v7tY\/1GcIZ+PrX5GcI+K+9WTJ0\/WucWNMmbSCQw7QhIToo1oU26ihw8f6uTkpFVKSbdu3erVb\/3WDamq2qFv\/eEf9sYM9bW9n+mYudy+fVs3b970ORh4v4x5b3e1dp+h6X0uXPfZ4R4V9yvuXe0NaYIvk05g+JtFpWL\/sPXVw3bVMn\/wUTfEd78rNU1X96sJmMChEvC6TMAERkhg0gnMvvYj1ZVy6p7C6MMPpXfekd57T5rP5S8TMAETMAETMIGrE3ACc3WG\/SN8\/LFm+kj88wLiK2fp\/fepWSbwNgG3TMAETMAENibgBGZjZOt1SFVS\/elM368\/0Tvq\/p2k99IXms3W6+8oEzABEzABEzCBYQJOYIbZXNmTknT2IEaffip9t\/qk\/Zeq+bEYvpt05cG3N4BHMgETMAETMIHREXACs4MtS0n65JNOKUk5Sxe+mzSf72AlnsIETMAETMAEpkFg\/wnMNDiudRVV1SUxVSXN518mMU0j8UO+ZDTzufxlAiZgAiZgAiawmoATmNWMthqRUvdtJQadz6UPf1wrp7OMBgNJDN9fQtRDsxleywRMwARMwATeEDj2ihOYPZyAlLonMUzdNNJ7+RM1qtV+5SzlLM3n0nwuzefSbNa6\/GICJmACJmACJtARcALTcdj5a1Wp\/eHejz6S6lr6fvWx3tEXek+ftnpfnwjN6k81m+18eZ7QBEzABFYQsNsE9kvACcwe+ackzWbdt5T4IV\/+ttIHHyVlJc1VCX23SeJvLvFjMnxnaT7X21\/8orzZTJrNpKaR5vO3\/W6ZgAmYgAmYwAQJOIE5oE1NSZrNuiczJDMkNTyhqapukTlL8WMxneXstWnUZjhkOSQzFwLOYvr+zOd9VttMYDQEvFATMIHjJuAE5gD3PyUpJamqpNms+3kZEhqSGZY7n0s8kZnN1D2+wYHq+sxw9mc+19J\/uoBHOSQ68\/lZsP+YgAmYgAmYwPgIOIEZyZ6lJM1m3dOZquoWzUOX975ba3b2X5Nm+lAf6\/30qeY6C8hZ7eMa9Xyl1Bl5YtM0Us5dO2epabq6X1cQsNsETMAETGCfBJzA7JP+JeZOqXsiw7eXUpJyVvsdpMhF5jmp\/eFffaT2h4L7\/g1JOleVlLNER57I8EiHkraWfOUs5SzN50uC7DIBEzABEzCB6yXgBOZ6+V7b6FXVPY2JXKSuu+8m0ea7Sfro7HHN2ew5q30Qc+E7RgTWtZSSlNJZ5NmflKS6Pqss+UOSgxgwytlMynlJJ7tMwARMwARMYLsEnMBsl+fOR6uq7okM\/+ZSXUtVJc1m0mzWJThtMnO2qvlcbSJDzjGbSbOZNHv3Y80\/\/rQL\/OKLrvz44\/a7SPP5WaehPylJKUk5S\/O52kdADIxyHurV2WczqWnUPvkhCZrNOvs6r7OZlPM6kY4xARMwAROYOIFLJjATpzKRy0tJms26vCQSmZzV5hv8\/Awih5jPzy94NjvPLchH8DfNuV+R6PBTxeijj6S67gJylnLu6n2vfJuKSfk2VdNI83m3GCZqmr4eb9voSyyazaSmkeZzaTaTGFtrfuUszedS00hNIzXNcMemkWYzaT6XcpZylnIejl\/05HxuyVnK+bztmgmYgAmYwKUJOIG5NLrxdExJms0kco+PPpJKcRUkKfO5NJupTW5SklKScpbmc7UPS8gZmkaaz6WcpZzPeqYkzWbS2VMbMTgJzZl58M9HX05e110fvo1VVVLO3SSrkhD6M3jOahdKIsTiSWxSwjOspjmfg4uhH\/1DQz1\/\/ONuLuLpF2Kt1GezoZ4iqbr11a\/qVx890o2vfU0iPsR4zK01vnKW5nNpPpfmc2k+l2azNTp+GZKzlLM0n0tNI83nUs5fOgeKnKX5XJrPpZy7oJylnKX5vGuv+5qzNJ9Ls5k0m0k5D\/eczaTZTJrNpNlMms+HYzf15Lxpj8vF5yzN51LTdGduNrvcOFftlbOUszSfS\/P55UfLWZrPN++fszSfb95vKj1ylnK+eDW2bI3A5BOYBw8eCA0Rw4eG\/FOzz2bSbCbNZtJs1iUzXCP308gDPvige2pDPlLmDNxviYt7cHkPz\/lslJSkqjqrSDlL83lbPX+ZzaTZrEte6lqqKokkhklSkur6PLavNptJJEoffdQtvK6lqpJS6sbp64ONhbL4pqElpSRVlVTXUl1Ldd3Z+14\/+ECqa6mqpJSklKSUusic1SZSXeviK+s8s9549Uqaz89qX\/7JWZrPpab50jBQsG4EcMCXYrPwDXR98\/1C+oboDwdKbEN9seMnDlFnLkqEjZghNY3arJc44hF11oxSGurZ8SQmRL9yburDvdUmibOZ1DTna6APYh3L+uIjZjaTZjMpZylnaT6XmkZqGiKG1TR6w511w7pp1J4R5qc93FuazaSmkZpGahqpadpruPXbv90mwcu6vuHNvIj5uBZEGy0boGmk+Vyaz6WcpZylpnn7eob6c10h5kExP3XWMJsN9e7sOXdl+ZqzNJuVlv56ztJ8LjWN1DTSbCbN511szl257DXWHmWsmXVjW9Z3Ppdms44TsbOZ1DTtvrVnkTGW9acPms2k2UxqGmk+l3Je1uuiL2epabp1MCeazaScL8ZOyDLpBIbE5MWLF0LUF\/fmPPMXAAAQAElEQVQNGz5EfdF\/DO3ZTKrr7kpTkrhfz2bn7dlMipyhqqSqklKSUupiclb7+cz7BfFejPd\/Wc5mXXzfa65nyp982iU2fQGLttlMms26+E8+6bKtlBajuvZ8LlWVlFKX9JCVIfrx5CjURV98raq356EvAkqUF3t1ltlMn\/\/pn+rnT57o9I\/+qAMZ\/T76qFtPF9n\/mlJnT0mqKqmqpKqSqkqqa4lr6CIuvs7nUs5Szp0vJamqpLqWqkpiHZ2n\/zUlqaqkqpJS6mJSklKSqkrtDbOzvv3KpnMImkaaz6WcpZSkququ96OP3o5fbOEvVVVdRM5Szl196JW5c1Z7IMs1RHxKURsuc+76k0BxoBHjMh4a7tkxmc+llKSqkuq6Ozt13fXirHW1\/lfmZI5STSPN52qT4P5enbVppLO4N8KakpSSVFVSVWFB\/WJOrhNxzQgbY6a0\/Kw1jdQ0UtNIxCNmSUmqKiln6ey9gGlQzEfSg6izDgQTbEMd8UU860X0oW\/4hvqGvWmkppGaRmoaifXnLOUsNU1E9ZfMw3z0aRq9dfbokRKvw2oaqWm6fozD+hmTa2L9aLi3eMr7JlGiL+vIWcq5G1PT\/pp0ArPJ1pHEbBI\/pVg+V+OeMfQ5g537JeK+HaJNX3jkLDWNxHsoJSklKWeJNu9N3ouMw\/uM9yhtxHsVRT1iIo42Y8Qc1JuG1tvKWcr5bZuqqvvwZcEMlNJCwBWaKa3unJJ+cZbAtDeziD6zibWgsPWVrJlEgxLQpdi0qurr1dkilr7lGPTD10UNv9KPOEQ9xqCOjXH6euPj+jgU1IlH1Lle1NcvbPhL0a+cm3rELpasCTF3VXUJU\/SnH+tY7LPYJib6cx2oqqS6lup6Mfq8zZqrqktYGIN5WUtdn9vOo\/trzFvXUl1LVSVVVXsNn\/\/H\/6iXf\/zH\/X3CSl\/mDMX1xlqwR2xfWddSVUlVJaUkpSSl1M4vxqiqvl6djesMMQ+K+anTv4scfk3p3JezxJs8Zymljt+59+0a86QkVZVU11Jdd2uuqvM4PlzOWxdrsfYoY82sG64Xe5xbUurmow\/9ia\/rbs2sjTHOoy\/W6IPoh+paqioppYuxQ5acO09K3bzMyXoYL6XON9HXSScw6yQlPHlBE93ftS+Lz9+6Xju8DUxJqiqJvrxXec\/wXqTkPRSiXddtl\/Z\/UJpG4vOps0gpSSl1rZz1JqZpJOJIfiLh4bOIOskNCU\/UsYfo043WveYsYYs+xLFmlHMXs+qV\/sSvitu1P2cp555Zq0qqKimlHuc1m9h4YFWVlNLbk122lZKU0vLeKUl1LTE3h46yqpb3WfSmJNGP\/lwHos7BRovx0Y4+dR2Wt8uU3m73tRiDORBzImxVpdP79\/t6nNu+jNNZbKtzz3q1ck6uOcS4q0aoa6mupbqW+uZPadUI3VNUPkQQc7MeRL2ul\/cnBlbEI9ZMm7EQ\/mUj1LVU11JdS3UtcQ0pSSlJjLWsL2MTU1VSXUvUWUNdL+t17qtrqa4l+iH6snbGZe3oPPpiDX\/EUta1lJJUVRLjXewxKcukE5h1dookB61KYl69eqXQ6emprIsM\/s7fOdU3v3kqyuBz\/37X\/qM\/OtX\/+B+n+v3f7xTt\/\/W\/Ojs+FP7f+Z1TEfOf\/3MXH3sZ4zEHNhKLppFyptWJpOa\/\/JfT1sZ7mDZqms6fs9okicSIZAaR3JSiXwg\/\/SMee1xfzrpwFnKWcr5ojz6LZc5SOeain3bOEtdKHeUs0Ye1hZpm\/TljjJylppGaZrO+9L8O5bzbdeQsNY30059ePM9cX85S00iwLvnjW0c5X+56cl7eL2epaSTWtc46RhVz\/75Ov\/nNThP4rM1Zb3406lr2C14LnOJeRdl96k3z9SgSGJITkpSrbOHjx4\/16NGjVt\/73vf08uVLa0MGf\/2vv9Q\/+ked\/t7feynaJUfa4f9n\/+yliPmbf7OLf\/HiU\/3xH79s9YMfvBSi\/eTJz\/X1r\/+Fnj\/\/mYihzj5\/7Ws39Hf\/7mmbqOQskfg8efLzNi760ZfYnKWmkZpGahqpadT2I2FBOXf9GSPnzvc3\/sYNIZIHylLYELavfvWW\/sE\/+D\/1ne\/8pf7JP\/n\/9C\/+xc\/fOjfYiGUeypLHf\/tvP2v7kKzhI4mijDZ9WFNcAwkYc0YMYzMGY1Iy9z\/8h5+3CWbEEUs\/RP0\/\/Ic\/b9dHPKIPoh\/jhZ8x1xFj0IcxQrTpiw8bY3NNsSZK2jFfxNBGtEvFeIy5jpiXPozFNXPtv\/ZrN1rW9MePj3WEH9bBn\/XiD7EWxgvRxsc10J9xaDM2YvyIoQ9tRB0740c\/yu9853P9yZ\/84uzs\/EL4YlzWzbpoM+6mYk7GY33MwxpROQ4x2JiDknaItbLmxfjwl\/ao42McxivFOrCjiO0r6Y\/CR50+cQ2L6ynj8LHmUPjWLZmLvpTr9iEetiS\/OXefHbSxLxuDOVC5ZhgFM64X0SZucax\/\/a\/\/b\/3tv\/0j\/dqvvdLXvvb\/6s\/\/\/OnZ\/2iteIrHB8nINPkEZhvJC3v69OnTs5vf81Z1XevevXvWjhn8xm\/ceYs57T\/8w9v6t\/\/2hv7+3\/\/l1kedJzfs2atXN9qnqTyV5ekOscRFP9p\/+Zeft0+GiCnFt4\/Ptrl9uoud\/ognQikxeqeUurJ8TUlKqbOwhj\/5k\/9d\/\/Jf\/nKrb3\/7jh48eE\/\/5t\/c0z\/9p\/daG5Ep6ewJ342zBPlX9Z\/+U+d79OhXW\/9PfnKrHS+lLoY2fVgfT5tZF+utKqznMczJGCHm\/tGPfknRPyUpJYlx6MlaHz++p2984167DvrRB9GP8fCzfnyIWK4jxHWx\/v\/+38+vgT6MEaIdY2Bj7HJNrIV2zBcxtBHtUjFejBlrirWwHtaHPWLow1jMlRKvallzTaj0wQe+KXVsWS\/+EGthvBBtfFxDShfHZvyIoQ9tRB0743e9uvn+1b\/6P86S4N84Oy+\/InwxblV1UbTpH9cLe\/RXf3VPiDoMuH4EC0QfxmMU9p41I+yMhVgTNuagxBdirfiDKWOHjzLs1PEh6ozDeKVYB3ZEDOvlM5b1U2e95XgRw\/z0iWugzbq5ZkR\/2sTjY82hGA8\/scyH6MOc2BBtYqI\/YyFsxLE2rg1RR9SJYS7WVlXdj6dQhzX2mP9b3\/rVdp9ibsalL4o5iYdRMGMcRJs4xLz0Ze4\/+IPf1S9+8USff36iv\/iLr7e6ceMVXSalSScw20pe2PGHDx\/q5OSkVUpJt27d2lzusxNmv\/u7N9pfTUPiEd8WXrZff+tv3RA3qVI86qU\/wh79f+u3bogx+dYzKuu0ETZE\/U\/\/9POzpPdn7bfOuAlWFadJ+uf\/\/Jb+\/b\/vEhPsJCJV1d2w\/vE\/PvcxN2tgvBDx2BBrR6yXMZiTOHzEMRsfmGdHtr1G7GVcxNIv4vlQpF\/0iTXgryo83ToZl1iuI8R1sf7f\/u3uGoiuKokxQlWFVWL8qlL7e4kW1xRzVZVEP9aNDdEuVVXdeLyWa4q1sB7Wx1qJiXkZg3lhgLDTP2LCx9zwJQbRZh0hxqkqqaqkqpJoo+hPn6o6Z5aShJ\/+VSWlJKUkVZWEnfHpy55Q59upPGmrqnNWjEkMZVV1Y8f1wh7x9A9RhwHXj2CBUurGYwzEelI6H4vx4JFSF4c\/2KQksdaqwtL1YWxaKUkpUevsjIEPpSTRj+ti\/SHajJ9S14f13r59S6yfOutlxJR4PY9h7JS6n9OnP17WzTUj+tPGnpJUVRLzVxWWbhz8xDIfog9zYkO0iYm56EkdG3GsjWtD1BF1YlLq2HGdzMuess6qYpRu\/v\/6X2+018lciHFTklKSqkqiH4IRYizGiT1jJOZiXvoyd0oSfYj9vd\/7f3TnzrcJm5wmncCwWyQxIdqINuWLFy\/O\/m+4+z0x1LFZ0yDAmxft+2pS0lnS+7m4ASI+UOKDp6q6D17sKXV11pzS+YceH1jY4jpSkogvbeGLMiUJP3HxQcecMVZVReTbJfHEscboRx8U45U+YvGVig\/nlLprIIY+ZQztGJ8681bV+VpSkrDhQ\/SN+bHTLkUM46FyPtZCP0R8xJUxVdXNm1L3c6T0IY6Yqup85WtKEuOxjlCMTT9EG1VV1zOlbm8ZEz8lfvpHGxt17IxfVV1f6s+enbbfOuXpH32qqvPxmlI3NutGxFeVVFVSSkRIKUnYGTvmoM6cjJeSlJJEHRtirJTO9xAfCsbEMAbjha2s4w87dXzEU6dkPVUlVZVUVRJtxsfP3N3KpZQkfNgYAz+iXVXn66sqqexfVVJVSSl1MdGXkvkpGYcyxirnrCqpqqSUOmtKHWf6cF3Rh7XFeIxFHVFHxLOubpTulTY+xsHPWHji20wpdU9r8BHHeIi5UFURLaUkMVYZx1jEYqOsqu5XY\/zSL\/2o6zTi176lTzqBISkpFQCwlfWyHXaXJnBdBFKS+ODhwymlt2fhQ4cPH\/wpve27bCul9XumJFXV6viUpJQkPlBLsW6ua9vXsHpFXURKUlVJrIm1wBPRrqouZtkrfapqWcTlfSlJVXX5\/st6sm7EtcIfsQdxk8QeDCjR0HgpSYxFf8qhuNKeklRVpaWrpySlJFWVtGzOLrp7ZU7WjVgDa8dWVZ0\/JYk210jZWbvXlCRs+BD9aVdV5y9fU5KqSsIfscQj2oh6rKOqzntHH9bGdVWVVFUSdVRVUlWdxw\/VUpIYi3nK5KOqhnpctKckVZXEvIxFeTFqmpZJJzDT3DJflQmYgAmYwLYJpCSlNDTq9dpTko4t+dgGUScw26DoMUzABEzABEzABHZKwAnMTnF7MhMwARPYnIB7mIAJXCTgBOYiE1tMwARMwARMwAQOnIATmAPfIC\/PBPZPwCswARMwgcMj4ATm8PbEKzIBEzABEzABE1hBwAnMCkB275+AV2ACJmACJmACiwScwCwScdsETMAETMAETODgCTiBWblFDjABEzABEzABEzg0Ak5gDm1HvB4TMAETMAETmAKBa74GJzDXDNjDm4AJmIAJmIAJbJ+AE5jtM\/WIJmACJmAC+yfgFUycgBOYiW+wL88ETMAETMAEpkjACcwUd9XXZAImsH8CXoEJmMC1EnACc614PbgJmIAJmIAJmMB1EHACcx1UPaYJ7J+AV2ACJmACkybgBGbS2+uLMwETMAETMIFpEph8AvPgwQOhvu3DXqovxrZLEnA3EzABEzABE7hGApNOYEhOXrx4IUS9jyO+UJ\/fNhO4CoHXr1\/r+9\/\/viivMo77Hi8Bzo7P0PHuv698mMBUE5jhK7bHBHZIgJvPD37wgx3O6KmmRsBnaGo76uvZFoFJJzA8WVkFiiczaFWc\/SZgAiZgAiYwfQLjucJJJzDrbANJDlqVxLx69UqWGWx6BuIMbtrP8T5rcQZ8hnwW4ixcpozzM8XyKBIYkhOSlMUN7LMtxty\/f18PHz7U48eP9ejRI8sMNjoDnBvOFKXPj98\/lzkDnJ1jGcirOAAABFVJREFUOkOXYeQ+w+8tzg\/3MO5lnKMpafIJzFDywibio1wmNv3p06d6\/vy5ZQY+Az4DPgM+A6M7A9zDlt3nxuqbdAJDgrLOU5ZVm0cSc3JyIssMfAamfgZ8fT7j0zsD3MNW3efG6J90AsOGkMSEaCPalCQ31BF1bJYJmIAJmIAJmMDhE5h0AkNSUiq2A1tZL9thd2kC+yDgOU3ABEzABNYjMOkEZj0EjjIBEzABEzABExgbAScwK3aMby+hFWETcfsytkGA81KqHDPspc11EwgCnI+oR4kNRTtKbCjaLk0AAotngnYpYkJhj\/bYSicwS3aMzeXbS4j6klC7TOAtApyZUDg4Q2GjHnaXJgCBvjOBre\/MDNkZxzpeApyLvquPM0QZfmJpI+phH1N5UAnMmMB5rSZgAiawTQLcSLY5nsc6PgLHdoacwBzfGfcV74AA\/0eDdjCVpzABEzCBpQT4LEJLg0bodAIzwk3zkg+fAP8nhKb4oXH49L1CEzCBkgCfRWhqn0dOYMpddt0EtkCAD4otDOMhTGA8BLzSgyUw5c8jJzAHe+y8sLESmNr\/5Yx1H7xuEzABacqfR05gfMJNwATGTsDrNwETOEICTmCWbDqP3sheEfUloXaZwBsCnBXODKIeDurYEPWwuzSBIQKcE84Loh5x1LEh6mF3aQKLBDgfnBNEPfzUsSHqYR9T6QRmxW6xsWhFmN3HTKDn2jkzaNGFDS3a3TYBCPSdDWwIfylsqLS5bgJ9ZwIbWqSDDS3ax9J2AjOWnfI6TcAETMAETMAE3hBwAvMGxWgrXrgJmIAJmIAJHB0BJzBHt+W+YBMwARMwARMYP4GrJzDjZ+ArMAETMAETMAETGBkBJzAj2zAv1wQOjQB\/i6FP17FO5rmOcT2mCeyDgOe8GgEnMFfj594mYAJnBPibDIs6M\/uPCZiACVwbAScw14bWA5uACZjAIRPw2kxg3AScwIx7\/7x6EzhoAnzLp1S52NJOfV0fccSHaFsmYALHR8AJzPHtua\/YBLZOIJKJKMsJym8t4cdHWdqpY1vl6\/NHP3yWCZjA8RBwAnM8e+0rNYFrI0ACUmrbEzF2jFnWw+bSBEzg+Ag4gTm+PfcVtwT8YgImYAImMGYCTmDGvHteuwkcCQF\/m+hINtqXaQIbEHACswGsbYZ6LBOYEgESjEXF9ZX2+PYPZWmnjo0+lLRLYcNnmYAJmEAQcAITJFyagAlcigDJRZ9isNIXNsrSTh1biHap0h71KImLuksTMIHJE3hzgU5g3qBwxQRMwARMwARMYCwEnMCMZae8ThMYIQE\/HRnhpnnJywnYezAEnMAczFZ4ISZgAiZgAiZgAusScAKzLinHmYAJmMD+CXgFJmACXxJwAvMlCBcmYAImYAImYALjIeAEZjx75ZWawP4JeAUmYAImcCAEnMAcyEZ4GSZgAiZgAiZgAusTcAKzPitH7p+AV2ACJmACJmACLYH\/HwAA\/\/9thxsbAAAABklEQVQDAE\/420Tdv5gwAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:39e50982]
%   data: {"dataType":"text","outputData":{"text":"[16:35:44][INFO]  Training complete. Final train\/val: 2.5966 \/ 2.6132\n","truncated":false}}
%---
%[output:51f7354f]
%   data: {"dataType":"text","outputData":{"text":"[16:35:44][INFO]  --- R05 | Section 8: SMILES Generation by Temperature Sampling  [Research L4] ---\n","truncated":false}}
%---
%[output:8aac22d1]
%   data: {"dataType":"text","outputData":{"text":"[16:35:44][INFO]  Generating 300 SMILES (T=0.80) ...\n","truncated":false}}
%---
%[output:535ee887]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   0% (  1\/300) Generating (before RL)\r[----------]   1% (  2\/300) Generating (before RL)\r[----------]   1% (  3\/300) Generating (before RL)\r[----------]   1% (  4\/300) Generating (before RL)\r[----------]   2% (  5\/300) Generating (before RL)\r[----------]   2% (  6\/300) Generating (before RL)\r[----------]   2% (  7\/300) Generating (before RL)\r[----------]   3% (  8\/300) Generating (before RL)\r[----------]   3% (  9\/300) Generating (before RL)\r[----------]   3% ( 10\/300) Generating (before RL)\r[----------]   4% ( 11\/300) Generating (before RL)\r[----------]   4% ( 12\/300) Generating (before RL)\r[----------]   4% ( 13\/300) Generating (before RL)\r[----------]   5% ( 14\/300) Generating (before RL)\r[#---------]   5% ( 15\/300) Generating (before RL)\r[#---------]   5% ( 16\/300) Generating (before RL)\r[#---------]   6% ( 17\/300) Generating (before RL)\r[#---------]   6% ( 18\/300) Generating (before RL)\r[#---------]   6% ( 19\/300) Generating (before RL)\r[#---------]   7% ( 20\/300) Generating (before RL)\r[#---------]   7% ( 21\/300) Generating (before RL)\r[#---------]   7% ( 22\/300) Generating (before RL)\r[#---------]   8% ( 23\/300) Generating (before RL)\r[#---------]   8% ( 24\/300) Generating (before RL)\r[#---------]   8% ( 25\/300) Generating (before RL)\r[#---------]   9% ( 26\/300) Generating (before RL)\r[#---------]   9% ( 27\/300) Generating (before RL)\r[#---------]   9% ( 28\/300) Generating (before RL)\r[#---------]  10% ( 29\/300) Generating (before RL)\r[#---------]  10% ( 30\/300) Generating (before RL)\r[#---------]  10% ( 31\/300) Generating (before RL)\r[#---------]  11% ( 32\/300) Generating (before RL)\r[#---------]  11% ( 33\/300) Generating (before RL)\r[#---------]  11% ( 34\/300) Generating (before RL)\r[#---------]  12% ( 35\/300) Generating (before RL)\r[#---------]  12% ( 36\/300) Generating (before RL)\r[#---------]  12% ( 37\/300) Generating (before RL)\r[#---------]  13% ( 38\/300) Generating (before RL)\r[#---------]  13% ( 39\/300) Generating (before RL)\r[#---------]  13% ( 40\/300) Generating (before RL)\r[#---------]  14% ( 41\/300) Generating (before RL)\r[#---------]  14% ( 42\/300) Generating (before RL)\r[#---------]  14% ( 43\/300) Generating (before RL)\r[#---------]  15% ( 44\/300) Generating (before RL)\r[##--------]  15% ( 45\/300) Generating (before RL)\r[##--------]  15% ( 46\/300) Generating (before RL)\r[##--------]  16% ( 47\/300) Generating (before RL)\r[##--------]  16% ( 48\/300) Generating (before RL)\r[##--------]  16% ( 49\/300) Generating (before RL)\r[##--------]  17% ( 50\/300) Generating (before RL)\r[##--------]  17% ( 51\/300) Generating (before RL)\r[##--------]  17% ( 52\/300) Generating (before RL)\r[##--------]  18% ( 53\/300) Generating (before RL)\r[##--------]  18% ( 54\/300) Generating (before RL)\r[##--------]  18% ( 55\/300) Generating (before RL)\r[##--------]  19% ( 56\/300) Generating (before RL)\r[##--------]  19% ( 57\/300) Generating (before RL)\r[##--------]  19% ( 58\/300) Generating (before RL)\r[##--------]  20% ( 59\/300) Generating (before RL)\r[##--------]  20% ( 60\/300) Generating (before RL)\r[##--------]  20% ( 61\/300) Generating (before RL)\r[##--------]  21% ( 62\/300) Generating (before RL)\r[##--------]  21% ( 63\/300) Generating (before RL)\r[##--------]  21% ( 64\/300) Generating (before RL)\r[##--------]  22% ( 65\/300) Generating (before RL)\r[##--------]  22% ( 66\/300) Generating (before RL)\r[##--------]  22% ( 67\/300) Generating (before RL)\r[##--------]  23% ( 68\/300) Generating (before RL)\r[##--------]  23% ( 69\/300) Generating (before RL)\r[##--------]  23% ( 70\/300) Generating (before RL)\r[##--------]  24% ( 71\/300) Generating (before RL)\r[##--------]  24% ( 72\/300) Generating (before RL)\r[##--------]  24% ( 73\/300) Generating (before RL)\r[##--------]  25% ( 74\/300) Generating (before RL)\r[###-------]  25% ( 75\/300) Generating (before RL)\r[###-------]  25% ( 76\/300) Generating (before RL)\r[###-------]  26% ( 77\/300) Generating (before RL)\r[###-------]  26% ( 78\/300) Generating (before RL)\r[###-------]  26% ( 79\/300) Generating (before RL)\r[###-------]  27% ( 80\/300) Generating (before RL)\r[###-------]  27% ( 81\/300) Generating (before RL)\r[###-------]  27% ( 82\/300) Generating (before RL)\r[###-------]  28% ( 83\/300) Generating (before RL)\r[###-------]  28% ( 84\/300) Generating (before RL)\r[###-------]  28% ( 85\/300) Generating (before RL)\r[###-------]  29% ( 86\/300) Generating (before RL)\r[###-------]  29% ( 87\/300) Generating (before RL)\r[###-------]  29% ( 88\/300) Generating (before RL)\r[###-------]  30% ( 89\/300) Generating (before RL)\r[###-------]  30% ( 90\/300) Generating (before RL)\r[###-------]  30% ( 91\/300) Generating (before RL)\r[###-------]  31% ( 92\/300) Generating (before RL)\r[###-------]  31% ( 93\/300) Generating (before RL)\r[###-------]  31% ( 94\/300) Generating (before RL)\r[###-------]  32% ( 95\/300) Generating (before RL)\r[###-------]  32% ( 96\/300) Generating (before RL)\r[###-------]  32% ( 97\/300) Generating (before RL)\r[###-------]  33% ( 98\/300) Generating (before RL)\r[###-------]  33% ( 99\/300) Generating (before RL)\r[###-------]  33% (100\/300) Generating (before RL)\r[###-------]  34% (101\/300) Generating (before RL)\r[###-------]  34% (102\/300) Generating (before RL)\r[###-------]  34% (103\/300) Generating (before RL)\r[###-------]  35% (104\/300) Generating (before RL)\r[####------]  35% (105\/300) Generating (before RL)\r[####------]  35% (106\/300) Generating (before RL)\r[####------]  36% (107\/300) Generating (before RL)\r[####------]  36% (108\/300) Generating (before RL)\r[####------]  36% (109\/300) Generating (before RL)\r[####------]  37% (110\/300) Generating (before RL)\r[####------]  37% (111\/300) Generating (before RL)\r[####------]  37% (112\/300) Generating (before RL)\r[####------]  38% (113\/300) Generating (before RL)\r[####------]  38% (114\/300) Generating (before RL)\r[####------]  38% (115\/300) Generating (before RL)\r[####------]  39% (116\/300) Generating (before RL)\r[####------]  39% (117\/300) Generating (before RL)\r[####------]  39% (118\/300) Generating (before RL)\r[####------]  40% (119\/300) Generating (before RL)\r[####------]  40% (120\/300) Generating (before RL)\r[####------]  40% (121\/300) Generating (before RL)\r[####------]  41% (122\/300) Generating (before RL)\r[####------]  41% (123\/300) Generating (before RL)\r[####------]  41% (124\/300) Generating (before RL)\r[####------]  42% (125\/300) Generating (before RL)\r[####------]  42% (126\/300) Generating (before RL)\r[####------]  42% (127\/300) Generating (before RL)\r[####------]  43% (128\/300) Generating (before RL)\r[####------]  43% (129\/300) Generating (before RL)\r[####------]  43% (130\/300) Generating (before RL)\r[####------]  44% (131\/300) Generating (before RL)\r[####------]  44% (132\/300) Generating (before RL)\r[####------]  44% (133\/300) Generating (before RL)\r[####------]  45% (134\/300) Generating (before RL)\r[#####-----]  45% (135\/300) Generating (before RL)\r[#####-----]  45% (136\/300) Generating (before RL)\r[#####-----]  46% (137\/300) Generating (before RL)\r[#####-----]  46% (138\/300) Generating (before RL)\r[#####-----]  46% (139\/300) Generating (before RL)\r[#####-----]  47% (140\/300) Generating (before RL)\r[#####-----]  47% (141\/300) Generating (before RL)\r[#####-----]  47% (142\/300) Generating (before RL)\r[#####-----]  48% (143\/300) Generating (before RL)\r[#####-----]  48% (144\/300) Generating (before RL)\r[#####-----]  48% (145\/300) Generating (before RL)\r[#####-----]  49% (146\/300) Generating (before RL)\r[#####-----]  49% (147\/300) Generating (before RL)\r[#####-----]  49% (148\/300) Generating (before RL)\r[#####-----]  50% (149\/300) Generating (before RL)\r[#####-----]  50% (150\/300) Generating (before RL)\r[#####-----]  50% (151\/300) Generating (before RL)\r[#####-----]  51% (152\/300) Generating (before RL)\r[#####-----]  51% (153\/300) Generating (before RL)\r[#####-----]  51% (154\/300) Generating (before RL)\r[#####-----]  52% (155\/300) Generating (before RL)\r[#####-----]  52% (156\/300) Generating (before RL)\r[#####-----]  52% (157\/300) Generating (before RL)\r[#####-----]  53% (158\/300) Generating (before RL)\r[#####-----]  53% (159\/300) Generating (before RL)\r[#####-----]  53% (160\/300) Generating (before RL)\r[#####-----]  54% (161\/300) Generating (before RL)\r[#####-----]  54% (162\/300) Generating (before RL)\r[#####-----]  54% (163\/300) Generating (before RL)\r[#####-----]  55% (164\/300) Generating (before RL)\r[######----]  55% (165\/300) Generating (before RL)\r[######----]  55% (166\/300) Generating (before RL)\r[######----]  56% (167\/300) Generating (before RL)\r[######----]  56% (168\/300) Generating (before RL)\r[######----]  56% (169\/300) Generating (before RL)\r[######----]  57% (170\/300) Generating (before RL)\r[######----]  57% (171\/300) Generating (before RL)\r[######----]  57% (172\/300) Generating (before RL)\r[######----]  58% (173\/300) Generating (before RL)\r[######----]  58% (174\/300) Generating (before RL)\r[######----]  58% (175\/300) Generating (before RL)\r[######----]  59% (176\/300) Generating (before RL)\r[######----]  59% (177\/300) Generating (before RL)\r[######----]  59% (178\/300) Generating (before RL)\r[######----]  60% (179\/300) Generating (before RL)\r[######----]  60% (180\/300) Generating (before RL)\r[######----]  60% (181\/300) Generating (before RL)\r[######----]  61% (182\/300) Generating (before RL)\r[######----]  61% (183\/300) Generating (before RL)\r[######----]  61% (184\/300) Generating (before RL)\r[######----]  62% (185\/300) Generating (before RL)\r[######----]  62% (186\/300) Generating (before RL)\r[######----]  62% (187\/300) Generating (before RL)\r[######----]  63% (188\/300) Generating (before RL)\r[######----]  63% (189\/300) Generating (before RL)\r[######----]  63% (190\/300) Generating (before RL)\r[######----]  64% (191\/300) Generating (before RL)\r[######----]  64% (192\/300) Generating (before RL)\r[######----]  64% (193\/300) Generating (before RL)\r[######----]  65% (194\/300) Generating (before RL)\r[#######---]  65% (195\/300) Generating (before RL)\r[#######---]  65% (196\/300) Generating (before RL)\r[#######---]  66% (197\/300) Generating (before RL)\r[#######---]  66% (198\/300) Generating (before RL)\r[#######---]  66% (199\/300) Generating (before RL)\r[#######---]  67% (200\/300) Generating (before RL)\r[#######---]  67% (201\/300) Generating (before RL)\r[#######---]  67% (202\/300) Generating (before RL)\r[#######---]  68% (203\/300) Generating (before RL)\r[#######---]  68% (204\/300) Generating (before RL)\r[#######---]  68% (205\/300) Generating (before RL)\r[#######---]  69% (206\/300) Generating (before RL)\r[#######---]  69% (207\/300) Generating (before RL)\r[#######---]  69% (208\/300) Generating (before RL)\r[#######---]  70% (209\/300) Generating (before RL)\r[#######---]  70% (210\/300) Generating (before RL)\r[#######---]  70% (211\/300) Generating (before RL)\r[#######---]  71% (212\/300) Generating (before RL)\r[#######---]  71% (213\/300) Generating (before RL)\r[#######---]  71% (214\/300) Generating (before RL)\r[#######---]  72% (215\/300) Generating (before RL)\r[#######---]  72% (216\/300) Generating (before RL)\r[#######---]  72% (217\/300) Generating (before RL)\r[#######---]  73% (218\/300) Generating (before RL)\r[#######---]  73% (219\/300) Generating (before RL)\r[#######---]  73% (220\/300) Generating (before RL)\r[#######---]  74% (221\/300) Generating (before RL)\r[#######---]  74% (222\/300) Generating (before RL)\r[#######---]  74% (223\/300) Generating (before RL)\r[#######---]  75% (224\/300) Generating (before RL)\r[########--]  75% (225\/300) Generating (before RL)\r[########--]  75% (226\/300) Generating (before RL)\r[########--]  76% (227\/300) Generating (before RL)\r[########--]  76% (228\/300) Generating (before RL)\r[########--]  76% (229\/300) Generating (before RL)\r[########--]  77% (230\/300) Generating (before RL)\r[########--]  77% (231\/300) Generating (before RL)\r[########--]  77% (232\/300) Generating (before RL)\r[########--]  78% (233\/300) Generating (before RL)\r[########--]  78% (234\/300) Generating (before RL)\r[########--]  78% (235\/300) Generating (before RL)\r[########--]  79% (236\/300) Generating (before RL)\r[########--]  79% (237\/300) Generating (before RL)\r[########--]  79% (238\/300) Generating (before RL)\r[########--]  80% (239\/300) Generating (before RL)\r[########--]  80% (240\/300) Generating (before RL)\r[########--]  80% (241\/300) Generating (before RL)\r[########--]  81% (242\/300) Generating (before RL)\r[########--]  81% (243\/300) Generating (before RL)\r[########--]  81% (244\/300) Generating (before RL)\r[########--]  82% (245\/300) Generating (before RL)\r[########--]  82% (246\/300) Generating (before RL)\r[########--]  82% (247\/300) Generating (before RL)\r[########--]  83% (248\/300) Generating (before RL)\r[########--]  83% (249\/300) Generating (before RL)\r[########--]  83% (250\/300) Generating (before RL)\r[########--]  84% (251\/300) Generating (before RL)\r[########--]  84% (252\/300) Generating (before RL)\r[########--]  84% (253\/300) Generating (before RL)\r[########--]  85% (254\/300) Generating (before RL)\r[#########-]  85% (255\/300) Generating (before RL)\r[#########-]  85% (256\/300) Generating (before RL)\r[#########-]  86% (257\/300) Generating (before RL)\r[#########-]  86% (258\/300) Generating (before RL)\r[#########-]  86% (259\/300) Generating (before RL)\r[#########-]  87% (260\/300) Generating (before RL)\r[#########-]  87% (261\/300) Generating (before RL)\r[#########-]  87% (262\/300) Generating (before RL)\r[#########-]  88% (263\/300) Generating (before RL)\r[#########-]  88% (264\/300) Generating (before RL)\r[#########-]  88% (265\/300) Generating (before RL)\r[#########-]  89% (266\/300) Generating (before RL)\r[#########-]  89% (267\/300) Generating (before RL)\r[#########-]  89% (268\/300) Generating (before RL)\r[#########-]  90% (269\/300) Generating (before RL)\r[#########-]  90% (270\/300) Generating (before RL)\r[#########-]  90% (271\/300) Generating (before RL)\r[#########-]  91% (272\/300) Generating (before RL)\r[#########-]  91% (273\/300) Generating (before RL)\r[#########-]  91% (274\/300) Generating (before RL)\r[#########-]  92% (275\/300) Generating (before RL)\r[#########-]  92% (276\/300) Generating (before RL)\r[#########-]  92% (277\/300) Generating (before RL)\r[#########-]  93% (278\/300) Generating (before RL)\r[#########-]  93% (279\/300) Generating (before RL)\r[#########-]  93% (280\/300) Generating (before RL)\r[#########-]  94% (281\/300) Generating (before RL)\r[#########-]  94% (282\/300) Generating (before RL)\r[#########-]  94% (283\/300) Generating (before RL)\r[#########-]  95% (284\/300) Generating (before RL)\r[##########]  95% (285\/300) Generating (before RL)\r[##########]  95% (286\/300) Generating (before RL)\r[##########]  96% (287\/300) Generating (before RL)\r[##########]  96% (288\/300) Generating (before RL)\r[##########]  96% (289\/300) Generating (before RL)\r[##########]  97% (290\/300) Generating (before RL)\r[##########]  97% (291\/300) Generating (before RL)\r[##########]  97% (292\/300) Generating (before RL)\r[##########]  98% (293\/300) Generating (before RL)\r[##########]  98% (294\/300) Generating (before RL)\r[##########]  98% (295\/300) Generating (before RL)\r[##########]  99% (296\/300) Generating (before RL)\r[##########]  99% (297\/300) Generating (before RL)\r[##########]  99% (298\/300) Generating (before RL)\r[##########] 100% (299\/300) Generating (before RL)\r[##########] 100% (300\/300) Generating (before RL)\n","truncated":false}}
%---
%[output:1ff661bd]
%   data: {"dataType":"text","outputData":{"text":"[16:36:24][INFO]  Sample of generated SMILES (first 8):\n","truncated":false}}
%---
%[output:083d873b]
%   data: {"dataType":"text","outputData":{"text":"[16:36:24][INFO]    [  1] CCCOCCOC((CCCCCC1CCCO1CHC=)C=C)CCCCC((CCCC1CCCCCC1(NCCC4CC)CCCCN1O)CCC)C2C=O=Cl(COOCC=H1)HCCC1C=1241\n[16:36:24][INFO]    [  2] C2CCCCCCCCC2C(CC(HC[CCC)C)@COCCCNCNCHCCCCCCCNCCCCCOCCCCCCNCNCCCCCCCOCNCHCCCCCNOCCCC@HSCOOCCO]CC(C)[\n[16:36:24][INFO]    [  3] CCC(1CCCC12)2C=O(H)[CCNCCCCCOCCCOCNOOCCOOCCNCC]C(C3)C(CCC(CCCC2=CNCO2CCC)CNCCCNC2[C)CCCCC-CCCOC]23[\n[16:36:24][INFO]    [  4] Br=H2CN(CC(C1213OC)NCOOC12ONC)COCC3C2[CCCCCCCNCCNC@COCCCCCC@CCCNCCCCOCCCC]CCCCCCCCCC=CCOC(NCOOCCC)12\n[16:36:24][INFO]    [  5] CC(=(CO=)CC)CCNCCC=(C)1CCCOCCNC=C1CCCCC=C(CCCOCNOCC(2CC1(CCC(CCCCCCCCCO(C5CCCC(1CCCC=CC1C))))))125=\n[16:36:24][INFO]    [  6] CCNO(C3C3CCC((ONCO(C))CCCCCCCCCC=C(C)CC=CCCCC)1HCCC1)(C(CC(=CC(3)CCC)C22(CCC(CC(CCCC(C1(C)))))))13C\n[16:36:24][INFO]    [  7] O((NOCSCC(CCCCCC1CC2OOCNC(C(C1C)(CC(C)CC(O((C)CC((C[NCCC)CCCCNCCCCC)]CN1=CCl))COC=C1C1CCCOCC)))))12(\n[16:36:24][INFO]    [  8] C(C(CCC)CCC2C(CC(COCCC)((=CCCCC[C)C)CC]C=CCNC(2)C(C32CCC))(C(H(CS(CCCCNNCN(C(C(C(CN)1)31C())))))))2\n","truncated":false}}
%---
%[output:792c1272]
%   data: {"dataType":"text","outputData":{"text":"[16:36:24][INFO]  --- R05 | Section 9: Validity, Uniqueness, Novelty, and Property Analysis  [Research L4] ---\n","truncated":false}}
%---
%[output:7809c526]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   0% (  1\/300) Validating (generated)\r[----------]   1% (  2\/300) Validating (generated)\r[----------]   1% (  3\/300) Validating (generated)\r[----------]   1% (  4\/300) Validating (generated)\r[----------]   2% (  5\/300) Validating (generated)\r[----------]   2% (  6\/300) Validating (generated)\r[----------]   2% (  7\/300) Validating (generated)\r[----------]   3% (  8\/300) Validating (generated)\r[----------]   3% (  9\/300) Validating (generated)\r[----------]   3% ( 10\/300) Validating (generated)\r[----------]   4% ( 11\/300) Validating (generated)\r[----------]   4% ( 12\/300) Validating (generated)\r[----------]   4% ( 13\/300) Validating (generated)\r[----------]   5% ( 14\/300) Validating (generated)\r[#---------]   5% ( 15\/300) Validating (generated)\r[#---------]   5% ( 16\/300) Validating (generated)\r[#---------]   6% ( 17\/300) Validating (generated)\r[#---------]   6% ( 18\/300) Validating (generated)\r[#---------]   6% ( 19\/300) Validating (generated)\r[#---------]   7% ( 20\/300) Validating (generated)\r[#---------]   7% ( 21\/300) Validating (generated)\r[#---------]   7% ( 22\/300) Validating (generated)\r[#---------]   8% ( 23\/300) Validating (generated)\r[#---------]   8% ( 24\/300) Validating (generated)\r[#---------]   8% ( 25\/300) Validating (generated)\r[#---------]   9% ( 26\/300) Validating (generated)\r[#---------]   9% ( 27\/300) Validating (generated)\r[#---------]   9% ( 28\/300) Validating (generated)\r[#---------]  10% ( 29\/300) Validating (generated)\r[#---------]  10% ( 30\/300) Validating (generated)\r[#---------]  10% ( 31\/300) Validating (generated)\r[#---------]  11% ( 32\/300) Validating (generated)\r[#---------]  11% ( 33\/300) Validating (generated)\r[#---------]  11% ( 34\/300) Validating (generated)\r[#---------]  12% ( 35\/300) Validating (generated)\r[#---------]  12% ( 36\/300) Validating (generated)\r[#---------]  12% ( 37\/300) Validating (generated)\r[#---------]  13% ( 38\/300) Validating (generated)\r[#---------]  13% ( 39\/300) Validating (generated)\r[#---------]  13% ( 40\/300) Validating (generated)\r[#---------]  14% ( 41\/300) Validating (generated)\r[#---------]  14% ( 42\/300) Validating (generated)\r[#---------]  14% ( 43\/300) Validating (generated)\r[#---------]  15% ( 44\/300) Validating (generated)\r[##--------]  15% ( 45\/300) Validating (generated)\r[##--------]  15% ( 46\/300) Validating (generated)\r[##--------]  16% ( 47\/300) Validating (generated)\r[##--------]  16% ( 48\/300) Validating (generated)\r[##--------]  16% ( 49\/300) Validating (generated)\r[##--------]  17% ( 50\/300) Validating (generated)\r[##--------]  17% ( 51\/300) Validating (generated)\r[##--------]  17% ( 52\/300) Validating (generated)\r[##--------]  18% ( 53\/300) Validating (generated)\r[##--------]  18% ( 54\/300) Validating (generated)\r[##--------]  18% ( 55\/300) Validating (generated)\r[##--------]  19% ( 56\/300) Validating (generated)\r[##--------]  19% ( 57\/300) Validating (generated)\r[##--------]  19% ( 58\/300) Validating (generated)\r[##--------]  20% ( 59\/300) Validating (generated)\r[##--------]  20% ( 60\/300) Validating (generated)\r[##--------]  20% ( 61\/300) Validating (generated)\r[##--------]  21% ( 62\/300) Validating (generated)\r[##--------]  21% ( 63\/300) Validating (generated)\r[##--------]  21% ( 64\/300) Validating (generated)\r[##--------]  22% ( 65\/300) Validating (generated)\r[##--------]  22% ( 66\/300) Validating (generated)\r[##--------]  22% ( 67\/300) Validating (generated)\r[##--------]  23% ( 68\/300) Validating (generated)\r[##--------]  23% ( 69\/300) Validating (generated)\r[##--------]  23% ( 70\/300) Validating (generated)\r[##--------]  24% ( 71\/300) Validating (generated)\r[##--------]  24% ( 72\/300) Validating (generated)\r[##--------]  24% ( 73\/300) Validating (generated)\r[##--------]  25% ( 74\/300) Validating (generated)\r[###-------]  25% ( 75\/300) Validating (generated)\r[###-------]  25% ( 76\/300) Validating (generated)\r[###-------]  26% ( 77\/300) Validating (generated)\r[###-------]  26% ( 78\/300) Validating (generated)\r[###-------]  26% ( 79\/300) Validating (generated)\r[###-------]  27% ( 80\/300) Validating (generated)\r[###-------]  27% ( 81\/300) Validating (generated)\r[###-------]  27% ( 82\/300) Validating (generated)\r[###-------]  28% ( 83\/300) Validating (generated)\r[###-------]  28% ( 84\/300) Validating (generated)\r[###-------]  28% ( 85\/300) Validating (generated)\r[###-------]  29% ( 86\/300) Validating (generated)\r[###-------]  29% ( 87\/300) Validating (generated)\r[###-------]  29% ( 88\/300) Validating (generated)\r[###-------]  30% ( 89\/300) Validating (generated)\r[###-------]  30% ( 90\/300) Validating (generated)\r[###-------]  30% ( 91\/300) Validating (generated)\r[###-------]  31% ( 92\/300) Validating (generated)\r[###-------]  31% ( 93\/300) Validating (generated)\r[###-------]  31% ( 94\/300) Validating (generated)\r[###-------]  32% ( 95\/300) Validating (generated)\r[###-------]  32% ( 96\/300) Validating (generated)\r[###-------]  32% ( 97\/300) Validating (generated)\r[###-------]  33% ( 98\/300) Validating (generated)\r[###-------]  33% ( 99\/300) Validating (generated)\r[###-------]  33% (100\/300) Validating (generated)\r[###-------]  34% (101\/300) Validating (generated)\r[###-------]  34% (102\/300) Validating (generated)\r[###-------]  34% (103\/300) Validating (generated)\r[###-------]  35% (104\/300) Validating (generated)\r[####------]  35% (105\/300) Validating (generated)\r[####------]  35% (106\/300) Validating (generated)\r[####------]  36% (107\/300) Validating (generated)\r[####------]  36% (108\/300) Validating (generated)\r[####------]  36% (109\/300) Validating (generated)\r[####------]  37% (110\/300) Validating (generated)\r[####------]  37% (111\/300) Validating (generated)\r[####------]  37% (112\/300) Validating (generated)\r[####------]  38% (113\/300) Validating (generated)\r[####------]  38% (114\/300) Validating (generated)\r[####------]  38% (115\/300) Validating (generated)\r[####------]  39% (116\/300) Validating (generated)\r[####------]  39% (117\/300) Validating (generated)\r[####------]  39% (118\/300) Validating (generated)\r[####------]  40% (119\/300) Validating (generated)\r[####------]  40% (120\/300) Validating (generated)\r[####------]  40% (121\/300) Validating (generated)\r[####------]  41% (122\/300) Validating (generated)\r[####------]  41% (123\/300) Validating (generated)\r[####------]  41% (124\/300) Validating (generated)\r[####------]  42% (125\/300) Validating (generated)\r[####------]  42% (126\/300) Validating (generated)\r[####------]  42% (127\/300) Validating (generated)\r[####------]  43% (128\/300) Validating (generated)\r[####------]  43% (129\/300) Validating (generated)\r[####------]  43% (130\/300) Validating (generated)\r[####------]  44% (131\/300) Validating (generated)\r[####------]  44% (132\/300) Validating (generated)\r[####------]  44% (133\/300) Validating (generated)\r[####------]  45% (134\/300) Validating (generated)\r[#####-----]  45% (135\/300) Validating (generated)\r[#####-----]  45% (136\/300) Validating (generated)\r[#####-----]  46% (137\/300) Validating (generated)\r[#####-----]  46% (138\/300) Validating (generated)\r[#####-----]  46% (139\/300) Validating (generated)\r[#####-----]  47% (140\/300) Validating (generated)\r[#####-----]  47% (141\/300) Validating (generated)\r[#####-----]  47% (142\/300) Validating (generated)\r[#####-----]  48% (143\/300) Validating (generated)\r[#####-----]  48% (144\/300) Validating (generated)\r[#####-----]  48% (145\/300) Validating (generated)\r[#####-----]  49% (146\/300) Validating (generated)\r[#####-----]  49% (147\/300) Validating (generated)\r[#####-----]  49% (148\/300) Validating (generated)\r[#####-----]  50% (149\/300) Validating (generated)\r[#####-----]  50% (150\/300) Validating (generated)\r[#####-----]  50% (151\/300) Validating (generated)\r[#####-----]  51% (152\/300) Validating (generated)\r[#####-----]  51% (153\/300) Validating (generated)\r[#####-----]  51% (154\/300) Validating (generated)\r[#####-----]  52% (155\/300) Validating (generated)\r[#####-----]  52% (156\/300) Validating (generated)\r[#####-----]  52% (157\/300) Validating (generated)\r[#####-----]  53% (158\/300) Validating (generated)\r[#####-----]  53% (159\/300) Validating (generated)\r[#####-----]  53% (160\/300) Validating (generated)\r[#####-----]  54% (161\/300) Validating (generated)\r[#####-----]  54% (162\/300) Validating (generated)\r[#####-----]  54% (163\/300) Validating (generated)\r[#####-----]  55% (164\/300) Validating (generated)\r[######----]  55% (165\/300) Validating (generated)\r[######----]  55% (166\/300) Validating (generated)\r[######----]  56% (167\/300) Validating (generated)\r[######----]  56% (168\/300) Validating (generated)\r[######----]  56% (169\/300) Validating (generated)\r[######----]  57% (170\/300) Validating (generated)\r[######----]  57% (171\/300) Validating (generated)\r[######----]  57% (172\/300) Validating (generated)\r[######----]  58% (173\/300) Validating (generated)\r[######----]  58% (174\/300) Validating (generated)\r[######----]  58% (175\/300) Validating (generated)\r[######----]  59% (176\/300) Validating (generated)\r[######----]  59% (177\/300) Validating (generated)\r[######----]  59% (178\/300) Validating (generated)\r[######----]  60% (179\/300) Validating (generated)\r[######----]  60% (180\/300) Validating (generated)\r[######----]  60% (181\/300) Validating (generated)\r[######----]  61% (182\/300) Validating (generated)\r[######----]  61% (183\/300) Validating (generated)\r[######----]  61% (184\/300) Validating (generated)\r[######----]  62% (185\/300) Validating (generated)\r[######----]  62% (186\/300) Validating (generated)\r[######----]  62% (187\/300) Validating (generated)\r[######----]  63% (188\/300) Validating (generated)\r[######----]  63% (189\/300) Validating (generated)\r[######----]  63% (190\/300) Validating (generated)\r[######----]  64% (191\/300) Validating (generated)\r[######----]  64% (192\/300) Validating (generated)\r[######----]  64% (193\/300) Validating (generated)\r[######----]  65% (194\/300) Validating (generated)\r[#######---]  65% (195\/300) Validating (generated)\r[#######---]  65% (196\/300) Validating (generated)\r[#######---]  66% (197\/300) Validating (generated)\r[#######---]  66% (198\/300) Validating (generated)\r[#######---]  66% (199\/300) Validating (generated)\r[#######---]  67% (200\/300) Validating (generated)\r[#######---]  67% (201\/300) Validating (generated)\r[#######---]  67% (202\/300) Validating (generated)\r[#######---]  68% (203\/300) Validating (generated)\r[#######---]  68% (204\/300) Validating (generated)\r[#######---]  68% (205\/300) Validating (generated)\r[#######---]  69% (206\/300) Validating (generated)\r[#######---]  69% (207\/300) Validating (generated)\r[#######---]  69% (208\/300) Validating (generated)\r[#######---]  70% (209\/300) Validating (generated)\r[#######---]  70% (210\/300) Validating (generated)\r[#######---]  70% (211\/300) Validating (generated)\r[#######---]  71% (212\/300) Validating (generated)\r[#######---]  71% (213\/300) Validating (generated)\r[#######---]  71% (214\/300) Validating (generated)\r[#######---]  72% (215\/300) Validating (generated)\r[#######---]  72% (216\/300) Validating (generated)\r[#######---]  72% (217\/300) Validating (generated)\r[#######---]  73% (218\/300) Validating (generated)\r[#######---]  73% (219\/300) Validating (generated)\r[#######---]  73% (220\/300) Validating (generated)\r[#######---]  74% (221\/300) Validating (generated)\r[#######---]  74% (222\/300) Validating (generated)\r[#######---]  74% (223\/300) Validating (generated)\r[#######---]  75% (224\/300) Validating (generated)\r[########--]  75% (225\/300) Validating (generated)\r[########--]  75% (226\/300) Validating (generated)\r[########--]  76% (227\/300) Validating (generated)\r[########--]  76% (228\/300) Validating (generated)\r[########--]  76% (229\/300) Validating (generated)\r[########--]  77% (230\/300) Validating (generated)\r[########--]  77% (231\/300) Validating (generated)\r[########--]  77% (232\/300) Validating (generated)\r[########--]  78% (233\/300) Validating (generated)\r[########--]  78% (234\/300) Validating (generated)\r[########--]  78% (235\/300) Validating (generated)\r[########--]  79% (236\/300) Validating (generated)\r[########--]  79% (237\/300) Validating (generated)\r[########--]  79% (238\/300) Validating (generated)\r[########--]  80% (239\/300) Validating (generated)\r[########--]  80% (240\/300) Validating (generated)\r[########--]  80% (241\/300) Validating (generated)\r[########--]  81% (242\/300) Validating (generated)\r[########--]  81% (243\/300) Validating (generated)\r[########--]  81% (244\/300) Validating (generated)\r[########--]  82% (245\/300) Validating (generated)\r[########--]  82% (246\/300) Validating (generated)\r[########--]  82% (247\/300) Validating (generated)\r[########--]  83% (248\/300) Validating (generated)\r[########--]  83% (249\/300) Validating (generated)\r[########--]  83% (250\/300) Validating (generated)\r[########--]  84% (251\/300) Validating (generated)\r[########--]  84% (252\/300) Validating (generated)\r[########--]  84% (253\/300) Validating (generated)\r[########--]  85% (254\/300) Validating (generated)\r[#########-]  85% (255\/300) Validating (generated)\r[#########-]  85% (256\/300) Validating (generated)\r[#########-]  86% (257\/300) Validating (generated)\r[#########-]  86% (258\/300) Validating (generated)\r[#########-]  86% (259\/300) Validating (generated)\r[#########-]  87% (260\/300) Validating (generated)\r[#########-]  87% (261\/300) Validating (generated)\r[#########-]  87% (262\/300) Validating (generated)\r[#########-]  88% (263\/300) Validating (generated)\r[#########-]  88% (264\/300) Validating (generated)\r[#########-]  88% (265\/300) Validating (generated)\r[#########-]  89% (266\/300) Validating (generated)\r[#########-]  89% (267\/300) Validating (generated)\r[#########-]  89% (268\/300) Validating (generated)\r[#########-]  90% (269\/300) Validating (generated)\r[#########-]  90% (270\/300) Validating (generated)\r[#########-]  90% (271\/300) Validating (generated)\r[#########-]  91% (272\/300) Validating (generated)\r[#########-]  91% (273\/300) Validating (generated)\r[#########-]  91% (274\/300) Validating (generated)\r[#########-]  92% (275\/300) Validating (generated)\r[#########-]  92% (276\/300) Validating (generated)\r[#########-]  92% (277\/300) Validating (generated)\r[#########-]  93% (278\/300) Validating (generated)\r[#########-]  93% (279\/300) Validating (generated)\r[#########-]  93% (280\/300) Validating (generated)\r[#########-]  94% (281\/300) Validating (generated)\r[#########-]  94% (282\/300) Validating (generated)\r[#########-]  94% (283\/300) Validating (generated)\r[#########-]  95% (284\/300) Validating (generated)\r[##########]  95% (285\/300) Validating (generated)\r[##########]  95% (286\/300) Validating (generated)\r[##########]  96% (287\/300) Validating (generated)\r[##########]  96% (288\/300) Validating (generated)\r[##########]  96% (289\/300) Validating (generated)\r[##########]  97% (290\/300) Validating (generated)\r[##########]  97% (291\/300) Validating (generated)\r[##########]  97% (292\/300) Validating (generated)\r[##########]  98% (293\/300) Validating (generated)\r[##########]  98% (294\/300) Validating (generated)\r[##########]  98% (295\/300) Validating (generated)\r[##########]  99% (296\/300) Validating (generated)\r[##########]  99% (297\/300) Validating (generated)\r[##########]  99% (298\/300) Validating (generated)\r[##########] 100% (299\/300) Validating (generated)\r[##########] 100% (300\/300) Validating (generated)\n","truncated":false}}
%---
%[output:0156bee2]
%   data: {"dataType":"text","outputData":{"text":"[16:36:31][INFO]  Generation before RL -- total 300\n","truncated":false}}
%---
%[output:27ca4e29]
%   data: {"dataType":"text","outputData":{"text":"[16:36:31][INFO]    Validity:    16\/300  (5.3%)\n","truncated":false}}
%---
%[output:3d30bebc]
%   data: {"dataType":"text","outputData":{"text":"[16:36:31][INFO]    Diversity:  11\/16  (68.8%)\n","truncated":false}}
%---
%[output:8f50052e]
%   data: {"dataType":"text","outputData":{"text":"[16:36:31][INFO]    Novelty:     16\/16  (100.0%)\n","truncated":false}}
%---
%[output:8f999b23]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aeydb4xeWX3fj+cZe2bM2piFwTt0IdYCZReIMKwaL0rrTfdFtc3SdpU0icZuwGoKadQqFCGzciqViLhCrVM2qOmLiJYKoqyUvuiLUF5VIlKlRjhEC7SCIEgMySzxIFNZWdb\/Zr3jPp8787PPc+bc597nPvd57rn3flf7nXN+v\/M7557zOffc+c0z8zxeuKP\/REAEREAEREAERKBlBBac\/hMBERABERABEZiQgMKbJqAEpukd0PVFQAREQAREQAQmJqAEZmJk6iACIiACzRPQDESg7wSUwPT9DtD6RUAEREAERKCFBJTAtHDTNGURaJ6AZiACIiACzRJQAtMsf11dBERABDpD4KGHHurMWma1EDGqj6wSmPpYaqQ5EtClREAE0iLAN+ZLly6lNakEZwMjWCU4tdZNSQlM67ZMExYBERCBtAjwDZlvzGnNKt3ZwApm6c6wHTNTAlNpn0Y7cSP6Gm3trwWTLqy+yjqq9OkCq9TWEO5DaNc933D80K7zerMcu4551jk\/xjLVMbdJx7Brh2VsHGJifvnqJ6AEZkqm3Kxk077wTTmsuouACIhAKwjwvOP5N6vJ2vhcA83qOkXjcu1QzK2oX147Y03TP2\/c5P01TlAJzBQwufm4CcMh8NEW+ttit3nuxrjONbCfNm7ZskqfsmN3Ma7O\/RrHp8q+TDK3KuOPm6+1xeYwq2vZNVUWE2APYntT3FMRdRBQAlORIjctN2\/F7uomAiIgAiIwfwK6YocIKIGZ0WbmJTckPqbYpWnDT2nCDmVtlGEbtu+njsxP3YTP5Pv8ethOm\/n8Er\/J9+fViY21+X7qvmLxvs9i8fl1symR32Z1K2n3hT9m4zf57dTxU5rMpjRZm19am19aOz6rx0prpzT5cfjMpo5C2\/dZG6X5KU34fZmf0vdb3fdT90WM2VanDEVM6PNt2k2+3+q0WZ0S2xc+k\/mx\/brZlMhvo44vFH6T34bPt6n7PurI\/FY3m9IX7Sbfb3XaqFOasH2Z30q\/rUrdxqEM++Mz5bXhD2PMpqQ9lO+njiyGusl8VUvGyXvWVx1T\/coTUAJTnlWpSG5oU9gBPze7CTuMwcZvMZTY+E3Y+E3Y1uaX+JEfZ3Urabc+5sP269jEmY8SG78JG78J29rySmLDOGz89LE6tgkfbXmyONr9OjaiP7I2v+77iB2nsB\/2uHjaiLFrUGLjN2HjN+GnTon8OnZM4RjYfhw2YixEm2\/jw8YfCj\/tJmyLoW5+Smxr80v8iBhfxJhtdeKom7CJMTssrZ0YhB3G+DbtxPnCZzHmx\/br2IhYFGuj3eTHXLp0yWFbW1Hpj+3XY\/0Y12IosSeNow99feGLjVPGR9+8sca1Mbb1C+tF\/YhHxCF\/HN\/Gj01sGREbijHK9FXMbAgogamZKzc0Coflxg\/92PjDWPyhz2ziw3Zs\/BZjJX7k21afpGRsfxz6YuOnHhPtMf+0vmnHpT+yefh185Upq\/Sr0qfMXPyYomvQjqwPe+jb+LHxU\/eF37etTmzYho3fYqzEj8yeZVnlOpP0IRYVraFMTNEYRe2wDq+DjT\/siz\/0jbMnjffHyuvLvMI2bPx+\/7BOO3G+Hxu\/76OOH1FHxPg2Pmz81ItErK+ieLXPnoASmNkzvnsFDkqou40TVMIxsMt2J9ZX1X6MUbZv1TgeFlzHV9WxxvXzx6c+LrblbTObPtxCzexiNQ08r\/urpunOZZh5MgnvF+xZL5JrhKp6TWNVtb\/6TU9ACUxFhlVuXvrENOkUYmPgKxqHg0ucr6I+1u738evWXrVkLOZFf0ps6iZsX8RYWx0l4\/njU69j3CpjcG3mY8KuMk4TfZhrTNPMhfFgwRiU2NTrFGP64jp1jt\/GsXwe1IuYlImJcaBfTLHYunyx6+Gra\/xJxoFrU9eeZJ4pxyqBmWJ3uPm4CcMhYr5JYsPxfLuucRgzNk\/8oapcMzp2OHCBXccYBZfY09zENW0SXBvWJvNPUjLGJPFcK+yDjT8cB3\/owyY21hbzET8vFV2\/qL2ueU5ynUli\/fnF9oCx8PtxRXX6FMVM0p43HvOKtcV8\/vVi\/eiD34+L1YkhNmyL+cIY2WkSUAIz5b7YoeAQmPDFhsVvMVbii8WO89HH+luJb1wf2oixeEps\/KHw046szffhR\/jy2v02i8kriQ3HI9b8tJnw0VYk4qzPuFg\/jnjscfGzbmMOvvzr4fftWJ35E2fCjsX5PmIsnhLbb7c6ftpN2HltxPjtFpdXEksf5MeYn9L3x+rE0N+EHYszH+0WayU+a7cSn7Wbb5LS78842NafOj4TtrX5JX6L8f1+3Y8hFttvL1OnD3194SvqSwx9wjjz04awLYY6Pl\/4rD2vJGbSPjZW2Jdx8Fn7pCV9GSPshy8mi6ONvmarrEagTwlMNUIlenEj+qILNmUo\/L5i7WV9k47DuGEfbPyh8CPfj+3Lb6MetmHjL6O8WPy+yoxlMdbPt63ulxZHid9K6qjILhMTjhH2sQcacb7wE4vwUxaJOJMfi8+3\/TptJt8f1i2GclxbXnvYx7fpg3zfpHX6m+hLndIUs\/GZLC4sw3bsMAY79JtNaSLOl\/kp8VtJ3Rd+ZD6\/7vvwI\/P5Zcwf+rB9+f3H1ekTu1\/xm8L+5rcybMemjdIXPpPvtzptVg9L2nyF7TGb+JgfX9iGnSfiYUQ7dWk6AkpgpuOn3iJQCwEeaDzYQuGv5QItHMRY9JlB27ZNe1W8Y+1kVLyuJiKUwDRBXdcUgQgBHmyhImG5LvrmNk7ZMMux86bGNVFeu\/wiIAL9JqAEpt\/7r9WLgAiIQPIENEERiBFQAhOjIp8IiIAIiIAIiEDSBJTAJL09mpwIiEDzBDQDERCBFAkogUlxVzQnERABERABERCBsQSUwIzFo0YRaJ6AZiACIiACIrCXgBKYvUzkEQEREAEREAERSJyAEpjEN6j56WkGIiACIiACIpAeASUw6e2JZiQCIiACIiACIlBAIPkEpmD+ahYBERABERABEeghASUwPdx0PqI9tuw8vx9bJsaPL1Ofdsywf5EdzimMn7Q9jJctArMkUHS\/lr024\/ga1484vz20rS3Pb+2TluPG89vy6nnX8+PzYkJ\/lT7hGHO2O385JTCd3+L4AsPDGNrxXt30TvNx9X3m1s27oV+r4t431XEvM9a8COZdK8\/vz8uPqWPd\/tiqz4+AEpj5sdaVREAERKB1BPgG73\/DL72AjgXCABYdW1arl6MEptXbV33y\/mHkUGL7o+Ez+X6\/bu2URf5YjN\/H6sSZfB91\/JShmLu1UcZs+tBmwjbh8+vYJvNThj5s81NKItAkAe5Hkz8P81npt9Vd5xqMSekLnynm933ULdZKfMhsytDGh3w\/dRNtJnzU80rakLVTl9IjoAQmvT1pfEYcWpIAE3Y4KXzWTolNDCW2CRt\/WVk\/Sr8vdXxlxwnjrD9jIOxxMbQRR4mIx0bU8VH3S+pSMgR6NRHuSe5HEzYAKM2HTZ3SRLspbLOYqiXjmbgG41CajxIbP8I2+X7qMT99xsnvR3\/sMB4\/PiupS+0hoASmPXuV3Ex5IJjyJjfpg8HGo\/THnHQcv6\/VGdNkvrDMa6\/j+uG1ZIvAPAjk3dNcm\/vahJ2imF8d8yozDjHw4nqU2NSlNAkogUlzX+YyKw7nNIeU\/r6mnbTNxcacdrywv41rZdiObW2U2JWljiKQCAHuZVMiU9I0RKAWAkpgasGoQUg+YhRi\/pgv1ncSHw9oxqWkH6Vv4\/NFm29bHb\/JfCpFoM0E7H6mrLIOO0tV+qbUp+z6bb2U\/vzpH\/r8dtXnT0AJzPyZz+OKpa8RO5D4OKwm7HBAfNZOiU0MJbYJO\/SbD78v\/NaP0m+bth6OjR0bE7+pzByILRMXu5Z8IlCVAPeciTHsPjQfNn5E3UQ7vjrEWKbYeNZGyfWJocQ2YeNH5qP0\/bRVEWMwlgk7Ng5+YmJt8qVNQAlM2vszk9lxYGMD+37qJj8Wn9nUTeajNB8ltgkbYVsZq9NmCtux80Qfvy1m40OxOPw8yEzYxFlJHRXZxEgiMCsC3H++7Dp5PrufKYnx461eVNKP\/haH7cv3+3WLMR+l+SixTdgm32d1StopUdk6cYg+pnE26wzbYz4bS2VzBGaTwDS0Hm4yU2wKsTbzWRnrJ19\/CPDgMvVn1Wmv1M4mZWym+JHfhu3Lb+tb3e5nymnWPm3\/aa49r77cM7F1xnzzmpOuk0+gMwmM3XjcaAjbXzY2fkTdb8Nn8v2qi4AINEuAs2pnkxLbnxE2fkTdb8Nn8v2qz54A3Ce5yqTxk4w9SWwK85hkvn2P7UwCU7SR425MHnyoaAy1i4AItIcAZxq1Z8aaqQiIwCQEepPAGBQeaGEyg41oszi\/fOGFFxy6ffu2k8Sgq\/eAf8+3pc65zZsrbUjnepIzO3ksz0ZTV89G29eVd0ba7u9dAhM+0LDHbSIH8+zZs+7kyZPu\/PnzbmNjY0Tf\/e533Te+8Q1HGbZ1yWZ9Wufo3rd9f8M9vXr16rijkHQbSYp\/lv16bOJF57rq3oZMq46TYr\/Y2r7yla+4X\/2l92fPR56RP\/dzP+fwpTj\/cXOKrW1cfJvaWNv3vve97Ifv2Flos683CQwPuNhG5fktlgfdxYsX3YULF9yZM2fc2traiF73ute5paWlEV8Y0wVb6xzd9y7u6aFDh+y2b6yscmHOcJiw4Bs3VtG5rrq\/XT4nsbXdunXLfe0733Mff\/Ld7kPvfZv7+te\/7lZXV1v3PIytreo9kFo\/1vbyyy+POw6tbVto7cyDifMA46FlwrYQfNiUiLq1UceHqJs\/LE+cOOGOHTvmlpeXR7SyspIlMKG\/a7bWObrvXdjfcE8XFxfD275xmzPJ2TRh26Tw+XXfJg4bUbe4sMw711X3N2RadZwU++WtDaaPvvF1DlFPce5Fc8pbW1G\/NrSzthTPNvfKtOpMAgMIHlQmbBM+6pSIui98yPep3kcCWnOKBDibJn9++LApTdimmM\/aVIqACLSfQKcSmPZvh1YgAiIgAiIgAiJQhoASmDKU5hSjy4iACIiACIiACJQjoASmHCdFiYAIiIAIiIAIJETAS2ASmpWmIgIiIAIiIAIiIAJjCCiBGQNHTSIgAiIgAiJQSEABjRBQAtMIdl1UBERABERABERgGgJKYKahp76VCPAhYqlqc3PToVTnN828Km2WOrWBQFJznOYebaovZx41df1pr5vUDTDHySiBmSNsXcpl\/6aU\/dMMfPR4anriiSfc6dOnHWVqc5t2Puvr6xl\/3YciMCsCfDDgqVOn7v7TAtPes\/Pqz3lv87nv69lWAjOrk6xxowT4ScP+aYbnnnvOSfNh8OEPf9jBPbop0zrVXwR2CXCP8c+u6FzP51zDuc9nWwnM7sFTMV8C\/KT22GOPuQcffDBpMUdf\/HQZym\/Pq9OnSlten0n98J7vDutqfSXAvcb9qbP9mBt3e5O3BwAAEABJREFU7mFUh+Dd13tNCUxfdz6BdfNqTA2\/Tprpy9U\/+dM\/M\/JrF\/\/j6f16EU5i82LGteX1kV8EUiags72zOzrbOxxm9VUJzKzIatxCAjzkeMn58Q8+454692xyes\/TH3CXv\/W1wnUQwD8aGJbmi\/knaSPWxFiSCKROQGd7Z4c4t9QoTdjIbCvxSZMRUAIzGa+90fJMTeCBh4+7tRT1yPGJ1saDiJ+4rLR6OAh+RNykbWG8bBFImYDO9r3d4cyjvHN\/L1K1sgSUwJQlpTgRKCDAw4kQSh5SCHtaMR6adhz1FwERqEbAzh8l5xpVG2m0F+OhUW9\/rGlXqgRmWoLqLwIBAR5uPJRQ0FTJZDxUqbM6iYAI1EaAc8i5RnUMyniojrH6OIYSmD7uemJrfumHm+5HCaoqJh5uPJRQ1TH8foyH6hrPH1t1EZglgbTP9uQrt3NY11lkPFTXeJOvqN09lMC0e\/9aPXveZslbAL\/4yY+43\/\/oenJiXsyPeYageej4vpiNDxEXljGfxYRtPNyQ306MJAKpEuDMcHY4Qzrbzvln1+qUnGtEPdW9THleSmBS3p2Oz42HXOofesX8mt4GHm6o6Xno+vUS6PJoOtvldpdzjcpFKyokoAQmJCJ77gR42KWsuQPRBUWgIwRSPtfMrSOYe7sMJTC93frmF85nRaT+QXa\/8L4nRz7IDmq85OsL3zzENctepzi27EiKE4HJCehsT8ZskvM6Sexks2hftBKY9u1ZZ2bMQ44Psvv4k+92v\/PzP5mcPvTet7mvfPPbI7x5ePCSry98I0EyRKDnBHS2e34DzGn5SmDmBFqXGSXgW4++8XUuVfnzzKuTzFgbyQwKbd9HGzaijqzul1aPtZvPj8nz4ZdEoAkCqZ5r5lWGh852GUrNxSiBqYk9P3GgmobTMC0gQPJgYrrUeeAh6vgQNjIfJTaiTgyibj5KhI826n6JHx+iThslNsKWREAEqhHgLJkYgTrnClHHh7CR+SixEXViEHXzUSJ8tFH3S\/z4EHXaKLERtrRDoKcJzM7i6\/q6ubnpzp07l\/2jguvr63v+ZqKu62ictAjwMEH+rHjQIN8XqxOD\/DYbi5I25LeHddpR6JctAiIwHQHOIPJH4awh3xerE4P8NhuLkjbkt4d12lHolz1KQAnMKI9K1g9+8APH33K87x1vyspKg\/S40+W\/vu7+6sX0VGVLeECZxvW3GMowjgcXfhS2+TbtJt+vugikQkBne3QnOnG2R5fUqKUEpkb8j77xtTWO1v2heBsjH3b1y\/\/tf7t\/+Jn\/mZyYF78rZ562GyQMPIR85bWZPyzDMca1+23WD5\/VbR6hD1sSgaYIcGZ0th\/ag98\/t36j+fFZXWcbGuOlBGY8H7XOkAAPOT4o7rnnnnOp6tnf++97CPCACWVBvh8fNiUK69gobDObNoRt8m3qJr899FmbShGYF4EZnu3anhU62\/O6G2Z3HSUws2OrkccQ4A+eESE87FIV82OebRfrkERgHgTsrHCtVM8182J+Ntc2l6yjr1IC09edb2jdPDh4afnUqVPZHz2fPHlS5RwYwBvu8G9o67txWa1iLAHuMe41nev5PdfgDfc+nu1eJDD2u0TK2OnDj2Jt8tVLgEOW8q+NPvvZz7pPfepT7vOf\/3xtL1Wn8usxuNe7mxpNBEYJ8GYG7rNU7vmy82j7uYf56E70w+p8AkNiYn8TQIntby02fkTdb1N9NgRIYh577DGXqt71rnelOrep5gX32eyoRhWBewR4NSDVsz1uXm0+9309251PYO4dq3iNxCXeMurld6S3b992MY1GumhMrJ98cZ7i0gyX8D6WLQIiIAIpE+h9AmObw6sv45IZfs94\/vx5t7GxMSISmytXrmTDbG1tZeXly5dHYsI+bbRZ5+bmZufWFe5FX9bJusO1Xr16Nbt\/9UUEREAE2kBACczuLpG8kMTsmnsKfsd45swZt7a2NqKjR4+6w4cPZ\/GLg8WsXF1dHYkJ+7TRZp1dXFe4F31ZJ+sO13ro0KHs\/tUXERABEWgDgTYlMDPhOS5p8S\/I73WPHTvmlpeXR7SysuKWlpay0IXBDs4wpgu2rbMLaxm3hr6sEwbhWhcXdxLw7GbWFxEQARFInMDOd9zEJznN9OyVFRIVhG3jmU2J\/DaLUSkCIiACIiAC7SbQzdl3PoFh20hMTNgmfNQpEXVJBERABERABEQgfQK9SGDS3wbNUAREQAS6S0ArE4FZEFACMwuqGlMEREAEREAERGCmBJTAzBSvBhcBEWiegGYgAiLQRQJKYLq4q1qTCIiACIiACHScgBKYjm+wltc8Ac1ABERABESgfgJKYOpnqhFFQAREQAREQARmTEAJzIwBNz+8ZiAC3STAZzeZYisc1xaLl08ERKBdBJTAtGu\/NFsREIEhAZITPrvJhD103\/0fO6\/tbpAqIiACrSYw8wSm1XQ0eREQAREQAREQgSQJKIFJcls0KREQgWkI8OpLmf78i9y3b992UjUGxvjO9rbbvnMnM8WyGssIt9ruy2xjOvhFCUwHN1VLEgER2CFgv0rasfZ+PXXqlDt\/\/rzb2NioRSREm5ubtYxV15zqGie2NtYK1Vu3brmtrS2q7vLly61bf2xtdXFrehzW9uKLL2Z707UvSmC6tqNajwiIQEagKHkh6MKFC+7MmTNubW2tFh09etStrq7WMlZdc6o8TsAktrYjR46A0R04cMAd2L8\/q7dx\/bG11cWt6XFY28GDB7O96doXJTBd21GtRwR6QIBfEZGgmLBt2fj8um+b38oTJ064Y8eOueXl5Vq0srLilpaWahmrrjnVNU7e2mC5MBi4hYUFqq1ce97a6mLX5DisbXFxMdubrn3ZueO6tiqtRwREoO0ECudP0mLyg\/FhU5qwJREQgW4RUALTrf3UakRABERABESgFwSUwPRim7XIiQmogwiIgAiIQNIElMAkvT33JsdfkhfpXrRqIiACIiACItBtAkpg0tzfkVmRuJw9e9adPHlyrNbX1x2xI51liIAIiIAIiEAHCSiBacGmkpRcvHjRPf7BZ9xT556N6j1Pf8AR04LlaIoiIAIiIAIiMDWBeAIz9bAaYBYEHnj4uFvL0yPHZ3FJjSkCIiACIiACSRJQApPktmhSIiACIiACbSSgOc+PgBKY+bHWlURABERABERABGoioASmJpAaRgREQASaJ5DGDPi7PVMaM9IsukhACUwXd1VrEgEREIGGCJC4+O+a1LsjG9qIHlxWCUwPNllLFIF5EdB1ROD73\/9+9o7Ijz\/5bveh974tq4uKCMyCwMIsBtWYIiACIiAC\/Sbw6Btf51C\/KWj1sySgBGaWdDX2nAnociIgAiIgAn0hoASmLzutdYqACIiACIhAhwh0KoF56KGHnCm2R7E281kZ61fWpzgREAEREAEREIH5EOhMAkMCcunSJWfC9hFi57WZn9Lvo7oIiIAIiIAIiMDMCVS6QGcSmEqr3+1EcoN2TRUiIAIiIAIiIAKJE+hNAjPu1RXa0Lgkhs82uH37tosp3ONYzDQ+G\/\/O9rbbzpHFTHMd9Y3vb1+42D2kUgR6R0ALbiWB3iQwtjskKSQrZvt188XKU6dOufPnz7uNjY0RkdhcuXIl67K1tZWVly9fHokJ+0xqb25uZuNev37DXbt2Larr169nMXVf2+bKOpmH2V0t+7JO9i9c69WrV7N7SF9EQAREoA0EepXAhMkLG4SPskgXLlxwZ86ccWtrayM6evSoO3z4cNZ9cbCYlaurqyMxYZ9J7SNHjmTjLq8su5WVlaiWDixlMXVf2+bKOmc1tl0jhbIv64R1uNZDhw5l95C+zJ2ALigCIlCBQGcSGF5JIRkxYRsPfH7dt4nDRtQtLixPnDjhjh075paXl0dEQrG0tJM8LAx2cIYxddjMZzAYuMXFxagGiwNCRuZWx3VtDFun2V0t+7JO9i9cK\/dWdhPpiwiIgAi0gMDOd9wWTLTMFElATH48PmxKE7Yp5rM2lSLQeQJaoAiIgAi0kECnEpgW8teURUAEREAEREAEKhBQAlMBmrrUSkCDiYAIiIAIiMDEBJTATIxMHURABERABERABJomoASm6R2o+fq8NTZPNV9Kw4mACIiACIhAYwSSTmB4ZxBqjE4LL8zn1Zw8edLFtL6+7khuWrgsTblDBDjTqENL0lJEoJcEml500gmMvTuIhx1qGlYbrv\/4B59xT517do\/e8\/QH3MWLF9uwBM2x4wR0rju+wVqeCMyJQNIJjDHQA89IFJcPPHzcrcX0yPHizooQgTkS0LmeI+xOXkqL6juBViQwvPqC\/Ade3zdO6xeBthPgTCOd67bvpOYvAs0QSDqB4eGG7AFniLDxm61SBESgPQQ4u4hzjGzm1PGbnXqp+YmACDRLIOkEhgcaiiHK88di5RMBEUiHAGcXxWaU54\/FyicCItBvAkknMLGfxmK+fm+hVt9PAu1ddewMx3ztXaFmPg0B3ilZpGnGV9\/uEEgygeFhhsBM6Us\/oUFFEoH2EbBzzMytbqXONVQkEpezZ89GPwbC\/2gIfSSE7hUIJJnA8DBDTJDSFz6peQKagQhMSsDOMf2sbiU+SQRIYPi4h7yPg+AjIvSRELpPjECSCYxNjoeb1VWKgAh0g4DOdTf2cZaryP04CD4iQh8JMUv0rRo7uQSGl5SNIPWYnLMIlSIgAm0gwDm2eVKPydpVioAIiEAZAsklMP5PZ9RjKrMwxYiACKRDgHNss6Eek7WrFAERmCGBDg2dXALTIbZaigiIgAiIwIwI8PcyeZrRJTVsYgSST2B4qdmY+XXzqRQBEWgfAf8s+\/X2rUQznpBAbeGnTp3KfbeS3qVUG+akB0o6geHBxkvNELQ6JbYkAiLQTgKcYZ3rdu7dtLPOe8XE\/JOMn\/dOJb1LaRKK7Y5NOoFpN1rNXgREIDkCmlBjBEhSij7jhVdVyk4w951KepdSWYStj2tFAuP\/xNZ64lqACIhARkDnOsPQmy8kMGU+46U3QLTQqQkkncDwMrP\/kPPrU69cA4jA\/AnoikMCk55rzr1p2H3P\/7SFTny+wnbZzRHIfeVEn\/HS3Ka09MpJJzAw5WFHifw6tiQCItBOAv5Z9uvhakhCaDdh+zGh7bdZH0rfr7oIiEA3CCSfwPCACtUN9A2sQpcUgUQIhGcau8rUxiUnjImqjKs+IiAC6RNIOoHh4cMDKlT6WDVDERCBPALzOtf23OB6eXPh7zJu377tpGoMjOud7W23feeOmVl5Z\/ueDd\/MOfxyh9hc7fSZLmZnDK4p7ezrEHsn\/59nAtNJgFqUCIhAegRIXsrMine9nD9\/3m1sbNQiEqLNzc1axqprTnWNE1sba4XzrVu33NbWFlV35cqVrLx166a7OfRjXL582Vns9es33LVr16K6efMG4W6aGBuDa5Zde2xtZfumHsfaXnzxxYxr174kncDwEBr301PXNkPrEYE+EKf\/msgAABAASURBVJjHuS773Lhw4YI7c+aMW1tbq0VHjx51q6urtYxV15zqGie2tiNHjmS37IEDB9yB\/fuz+n333ZeVBw4suf27PphY7PLKsltZWYlqaWkp67u8XD3GxuCaZdceW1vZvvOJq35\/sraDBw9mXLv2JekExh5ClL66tglajwj0iQBnmfVS+sIXypIdi8O2GHxWD0viaEfUw3azT5w44Y4dO+b4hlmH+MbMN9A6xkptjLy1wXJhMHALCwtUs8SEysJgwQ0Wdny2FvyDwcAtLi5GRVsWs1g9xsawa5Yp89ZWpm\/qMawN3nDtmnburkRXxYMnpkSnq2mJgAiUIBA70\/jyutJm8mPwYVtJ3Rd+5PtUr0ZAvUQgRQJJJzAA4ycoZHXKSUV\/U6zvuLZYvHwiIALTEfDPHPXpRlNvERCBPhJIOoHhweb\/BEUd3yQbRTz9TNh+f+y8Nj9OdREQgXoI2Jmz0Th\/+MzeW8ojAiIgAnsJJJ3A7J1ucx7+kjvvLXnhrPLiqvptfL21cOctgVU5qt94fnafqRQBERCBNhDofQLDT39lNirv7ZYkNva2QXsb4SRv3yvzFrw63n5Y5a2F\/txYJ\/PwfV2sx9bZxXWypnCtV69eLXMUFCMCIiACSRBIOoEhubCXlikRvlmQKxo77+2WvEXt8OHD2ZQWB4tZOcnb98q8Ba+Otx\/yzggmV3VurLNq3zJrTCWmL+uEd7jWQ4cOcYvMXJxhzhsXokT4sCUREAERKEsg6QSGRfBg84WvbpV5gOa93ZK3qFlysDDYwVnv2+qWs7d4smbeHsjb4WKiLYvJefuhtVedm62zav+29OvLOtmPcK3cV9xD85B\/pqnP45q6hgiIQLcI7HzHTWhNJBNFmmS6PBz98bCtP36\/7tvmVykCIjA9Ac5Wkaa\/ikYQARHoE4HCBGbeMEgwTFzb6lbim1TWl9LvazalyW9XXQREoB4Cdr4oGZHSFz5JBERABCYhkFwCM8nkFSsCIiACIiACiRLQtGZMQAnMjAFreBEQAREQAREQgfoJJJ3A8BJz+HtzfPVj0IgiIALzIsAZ1rmeA21dQgQ6TiDpBAb2POx84ZNEQATaTcA\/09TbvRrNXgREoAkCyScwTUCZ9ppnz551fEjYtOOovwi0mICmLgIiIAIzJaAEZgZ4L168OINRNaQIiIAIiIAIiIARUAJjJFR2i4BWIwIiIAIi0GkCSmA6vb1anAiIgAiIgAh0k0DSCYy9U6GF6DVlERCBHAI61zlg5BYBEZiIQNIJDO9OQHrgTbSnChaBpAlwppHOddLbpMmJQEMEyl826QTGlsHDDumBZ0RUikD7CXCmkc51+\/dSKxCBJgi0IoGxBxwPO4TdBCxdUwREoD4CnGPEmUbU6xtdI4lANQLq1R4CSScwPNAQDzdkWKnjN1ulCIhAewhwdhHnGNnMqeM3W6UIiIAIjCOQdALDAw3FFpDnj8XKJwIikA4Bzi6KzSjPH4vtpm\/+q+JDN01lrz5pvD\/uSz\/c9E3VRaAygaQTmNhPYzFf5dWrowiIwNwJxM5wzDf3ifXwgiQifHL4yZMnHVpfXy\/8FHG\/z6lTp0pRo8+nP\/3pLPaLn\/yIQz9SIpPx0JfqBJJMYHiYIZZF6Us\/oUGluniQjFP1kdWzCwRmuQY7x1zD6lbqXENl\/uJZwCeHf\/zJd7sPvfdtjnrRLMI+RfG0f\/\/738\/G\/vkfW3ZPv\/1Bd\/lbX8MticBUBBam6j2jzjzMEMNT+sInVSfAT0z8pJWn9RI\/gVW\/unr2mYCdYxhY3Up8UnMEHn3j6xyaZAbEo0n6vPm+gXv72msm6aJYEcglkGQCY7Pl4WZ1lfUQePyDz7inzj0b1Xue\/kD2U1I9V6oyivr0gYDOdR92OX+N+\/Yl\/W0nf+JqSY5AcncSLykbJeoxWbvKyQk88PBxt5anR45PPqB6iEAJApxjC6Mek7WrFAEREIEyBJJLYPyfzqjHVGZhVWLURwREYDYEOMc2MvWYrF2lCIiACJQhkFwCU2bSihEBERABERABEUiGQCMTSS6Bib20HPoaIaWLioAIVCYQnuGYXXlwdRQBEeglgeQSmNhLy6GvlzulRYtAiwmEZzhmt3h5mnrTBHT9XhJILoHp5S5o0SIgAiIgAiIgAhMRSC6B4aVlWwH1mKxdpQiIQDsIcI5tptRjsvYWlpqyCIhAAwSSS2B4adk4UI\/J2lWKgAi0gwDn2GZKPSZrVykCIiACZQgkl8CUmbRiREAEPAKqioAIiEAPCSSfwIQvNfdwj7RkEegcAZ3rzm2pFiQCcyeQdALDQy58qRlfHiXaTLEY2kI\/Pl9hu+xCAgoQgYkIcN4mOdcTDa7gZAjcvHEzmbloIt0kkHQCMwny8KGI7fcPbb\/Nf5j6ftVFQAREQATKEbh161YWePbs2az86lefd89\/9atZ3XyZoS8iUBOB9icwJUGQpOSFktygvHb5RUAEREAExhPY2no5C3jr334yK+9\/01vcqx94MKubLzP0RQRqIpBcAkMiYWKNVrcSX90iuUFcI2\/sF154wd2+fTuqWJ+82Cp+G\/\/O9rbbztWdLCw\/pqidsXdiqsxRfeL3Rpu4ZDfQjL5wtkxcwupW4pO6QeANj7wrW8jyfYcdwjAfdSkdAm2fSXIJDIlEkeqEzrXKjHfq1Cl3\/vx5t7GxMSISmytXrmRDbG1tZSVfLl++PBIX9pvE3tzcZEh3\/foNd+3atahu3rwxNqaonXEtJjZ31sk8Jpl3G2P7sk72Jlzr1atXs3toFl84Z0WaxXU1pgiIQHcJJJfAhKjtJzS\/DGOmsRm3TP8LFy64M2fOuLW1tREdPXrUHT58OBticbCYlXxZXV0diQv7TWIfOXKEId3yyrJbWVmJamlpaSdmOR5T1M64FhObO+uM+SdZRxti+7JO9iJc66FDh7J7aB5fOHeh5nFdXSMlApqLCExHIOkEhgccP7WxREpEPSbaiDdhWxw+q4clcbQj6mG72SdOnHDHjh1zy8MEwZf\/jX9hcA+nH1NHnXkMBgO3uLgYFW1ZzGI8pqidcS0mNl9bZ6ytS76+rJM9C9fKPcA9NGv5Z40zh2Z9TY0vAiLQPQL3vuN2YG08CE3+cvBhW0ndF37k+1QXARHoNgGtTgREoN0EOpXAtHsrNHsREIFJCPBKjinWj7aYXz4REIFuEEg6gbFXRSh5GCHq3UCvVfSbQH9Xb2eYkjONqE9CxPrQD2H7\/UPbb1NdBESgGwSSTmB8xDykkO9TXQREoN0EONOo7lWUHZN3YrXpre51z9W4Zx+\/cKfcxyjc63PHbe\/2ob\/5rbwzbBv+n5nb2ztjY5iPPtt7PhZiJy7exkc9oKKYnfa6WbV5PLh3UcknMPwk5auLm9DEmnRNEWiSgH+mqTc1l7yPR+Bt5lVEQtSmjxtgrrDnU3TtYyBiH6MAC1vbvT43nfWh\/8sv73yMxI3df0LglVdINl5heEd7Vhl+2d7e8cU+FsI+yiHWxkc9oKIYa89bB2sJZWsL\/V2wWduLL744JN+9\/5NOYHiw8ZOUL3zd2watSAT6Q4Az7J9p6viaIJD38Qi8zbyKwremVxljnn3sIxoOHDjgDuzfn21B3scl2Nru9Vm624f+9i62\/bvjLAwW3L6FQTYm7Vll+MV89k443g1nso9yiLWVjbEx8tYR42tri7W13cfaDh48OCTfvf8XmlmSrioCIiACzRPI+3gEvoFWEd9k+QZapW9TfdiFhcHALSwsUN3zURE2L39tBC4MFu72WRgM3L59O\/0XFwc0u4V9+4Zy2X+DYWxWGX5Z2Df8Mvx\/MIwj6fE1GI4zbHKxNosbFMRYu827TOmvrUx8m2JYG+zg2jXt3HFdW5XWIwIi0GkC9qoNr9wgbFswttVVikDnCGhBdwkkl8Dw8DExS6tbiU8SARFoFwE7v5TMnNIXvklF0mLy++LDtpK6JAIi0D0CySUwPHSK1L1t0IpEoNsEis407d0m0JnVtWYh\/PHqOLVmIZpoLoHkEphwpv5PadTDdtkiIALtI8BZ9tW+FWjGqRPgHWYnT550eVpfX3ckOKmvQ\/PLJ5B0AsMDjp\/MfOHLX45aREAEUifAGfbPNHV8peatIBEoSeDxDz7jnjr3bFTvefoD7uLFiyVHUliqBJJOYFKFpnmJgAiIgAikTeCBh4+7tTw9cjztyWt2pQgogSmFSUEikBHQFxHoLQE+wA4ZgJs3bt79gLpbN2+aW6UIzI1A0gmMvbTMy8smfHOjM8WF9LvVKeCpa6cJcIbtPFuJr9OLbvnieJ6dO3fOnT592r3\/\/e\/PVvPVrz7vvvHNb2b1559\/3n3nz76T1fVFBOZFIOkEBgg82Hzha4P4A7JJ\/kiMB0Se7q5XFRHoCAH\/TFPvyLI6uwyeTfzNyE\/8kw+74\/9oJ4G5\/01vca\/5Gz+Wrfm1P\/ZWd9\/9q1ldX0RgXgSSTmD46WxeIOq+zvve8abSfyTGw+Hs2bO5fy1PMlT3\/DSeCDRFoM3nuilmqVz39W\/98ezvSpjP8n2H3YGVV1F1S6865PavdPPj6rMF6kuSBCZJYOa+AH4ya+vD7tE3vrY0LxIYfrp5POev5vmL+dKDKVAEEifQ5nOdOFpNTwR6RSDpBMaSF0pfXd2h3L+a11\/Md3XLe7kuzjILp\/SFTxKBbhLQqmZBIOkEhp\/UYpoFCI0pAiIwHwKxM41vPlfXVURABLpCIMkERj+VdeX20jpE4B4Bnet7LOZd0\/VEoIsEkktgeMjx05gJu4vgtSYR6BMBzrGdaUrsPq1faxUBEaifQHIJTP1L1IgiIALNEtDVRUAERKB+Akpg6meqEUVABERABERABGZMIMkEhpeXTazf6lbik0SgLAHFpUHAzi8lM6L0hU8SAREQgbIEkktg+P14kcouTnEiIAJpECg607SnMVPNQgREoC0Ekktg2gKu\/DwVKQIiIAIiIAIiUDcBJTB1E9V4IiACIiACIiAC0xMoGEEJTAEgNYuACIiACIiACKRHQAlMenuiGYmACIiACDRPQDNInEAvEpiidzrQnvg+aXoiIAIiIAIiIAIegc4nMCQnvMPBhO2t34W236a6CIiACDRGQBcWAREYS6DzCczY1Q8bSWyGReH\/L7zwgrt9+3ZU4zrn9fH91v\/O9rbbjupOFpLfTr+imKL2e2P4c1M9vudd5JLdZPoiAiIgAi0h0PsEpuw+nTp1yp0\/f95tbGyMiMTmypUr2TBbW1tZyRerX758eSQ+7I+9ublJF3f9+g137dq1Pbp588bYdvoUxRS1+2PE5sw6mSfz7bL6sk72MFzr1atXs\/ts94sKERABEUiagBKYkttz4cIFd+bMGbe2tjaio0ePusOHD2ejLA4Ws5IvVl9dXR2JD\/tjHzlyhC5ueWXZrays7NHS0tJO+3K8nT5FMUXt\/hixObPOmJ\/5d0l9WSd7Fq710KFD2X2mLyIgAiLQBgJKYEru0oncmua5AAAQAElEQVQTJ9yxY8fc8jCJ8OV\/418Y3MNpdT92XJ1pDAYDt7i4uEf4s\/bFeDt9imKK2v0xYvO0dcbaZuILOM\/rGn1ZJzzDtXIPcJ9JIiACItAGAve+47ZhthXmyN+48Ie6JmwbBp\/VVYqACIiACIiACLSHQOcTGLaCpMWEbcJH3Urqu1IhAiIgAiIgAiKQMIFeJDAJ89fUREAEREAERKBDBOa3FCUw82OtK4mACIiACIiACNREQAlMTSA1jAiIgAiIQPMEJpkBHyWA+IgIRN00yTiKbYaAEphmuOuqIiACIiACDRPg871OnjzpnnjiCXf69OmsxEbr6+uOZKbhKeryYwgogRkDR00iIAIiMBkBRc+LwEs\/3HQ\/imiS6z\/+wWfcU+eedU9+7Dfd3\/3wv3V\/\/5lPZfZ7nv6Au3jx4iRDKbYBAkpgGoCuS4qACIiACFQn8JoDC+6Ln\/yI+\/2Pru8R\/rIjP\/Dwcbc21ANve5d7\/Vt\/fFh\/11BD3yPHyw6huAYJKIFpEL4uLQJ1E9B4ItAHAle3tt3jb3lDttRf+TvvdP\/4+Jv31DOHvnSagBKYTm+vFicCIiAC3STw9rX7s4W9\/YHXuLevvWZPPXPoS6cJKIHp9PbOe3G6ngiIgAg0S2DrxrVmJ6Crz42AEpi5odaFREAEREAEREAE6iLQqQSmLigaRwREQAREQAREIG0CSmDS3h\/NTgREQAREQARmTaCV4yuBaeW2adIiIAIiIAIi0G8CSmD6vf9avQiIgAg0T0AzEIEKBJTAVICmLiIgAvMj8NBDDzlT7KrWRmnt1H2ZX6UIiEB3CCiB6c5eaiUi0DkCJCGXLl1yJmx\/kdjWRolt7dgm8+WUcouACLSQgBKYFm6apiwCIlBMgGQGjYvkH+u7ffu266uMzZ3tbbd9505mxlhkDcMv23e23Z2hhtVheWcoam5Y3qtvb++Mc2c43vD\/LMB8GObLrsl1R7Tbd8S37bZH7N2Y3YH864zUR\/rkjLEbQz\/\/GswTxVi00cdauiglMF3cVa2pXQQ025kQsFdfxiUxp06dcufPn3cbGxu1iIRoc3OzlrHqmtO4cZgr8G\/duuW2traousuXL++Zv8XdvHnT3bxxM4t75RWSglfu1klIMBiL0m83H\/7t7Z0+16\/fcNeuXRvRzZs3CHGxNou1GBIOgv3rUL8zTErwlxnDj7lx4958rl+\/zhBRFuN4ptjGPfniiy9m6+naFyUwXdtRrUcERCD7lVMZDBcuXHBnzpxxa2trtejo0aNudXW1lrHqmtO4cY4cOZJhOnDggDuwf39Wj83f4paWltzS8lIWtzBYcPsWBl59IaszFhW\/3Xz4rc\/y8rJbWVkZ0dJwfGJibRZrMQsLO9fzr7NT3\/GXGcOPoX7w4MFsPksHdtYYYzGOZ4pt3JOsC65d085Od21VWs8kBBQrAp0jMO5VF3+xJ06ccMeOHXN886pDfJPlG2wdY81rDHgsDAbOEoK86xI3GCYsC0NRX9i3zy3sc9l\/C8P68P+sPhgsZCW+hd1289Fw17c4cIuLiyMaDOdBzCDSZrEWs2\/fPkKHc9g3lMv+Wxj6hv9n9TJjWAxjmrgOfgbJY9EmP\/cka2I9XdPOnda1VWk9IiACnSDAr4FIRkzYtjB82JQmbNopQx9+SQREoDsEmk9gusNSKxEBEZgBAZIRkz88PmxKE7Yp5rM2lSIgAu0noARmxnvIH1Ch8DL4TGHbOPtHP9x0yI8Jbb+tSt3m5Zf8ER+qMp76iIAIiIAI1E+g7yMqgZnxHcC7HE6ePOl+4X1POhICLkf50X\/+zxx+9LGPfQx3oV4aJi\/\/6zP\/zv3+R9fdFz\/5kSyRIXnBh104QMkAmzNzMz3xxBPu9OnT7hd\/8RfvrqPkcAoTAREQAREQgdoJKIGpHenogO97x5syx1e++e2s5AsJjNm0Y+MvEgnM5W99zT3+ljc4SuJ9H3YdevyDz7inzj07oic\/9pvuHT+97i5evFjHJTSGCIhA6wl0fwE8m8ep+wTSXqESmBnvz6NvfO3YKxS1xzq\/fe3+Pe6Yb09QSccDDx93a4EeeNu73Ovf+s6SIyhMBERABNpPIPZqtL0qTbm+vq5XpBvcZiUwDcLXpUVABKoTUE8RmDWB2KvR9ur0e57+gF6RnvUGFIyvBKYAkJpFQAREQAT6SSD2avTdV6cfOd5PKAmtulMJjH3uA2WMMX6TtZttpflVisB4AmoVAREQARFokkBnEhgSEPvcB0psHyw2fhO2tZuP0nwqRUAEREAEREAE0iXQmQRmGsQkM2iaMebdV9cTAREQAREQgT4TUAIz3H1eeUHjkhjeSnf79m0X03CIPf\/fuXMn81mJYX2px8S\/osq\/sLpXO2Ntb++UNuZOfMzHvxIbajduO\/T7dn4M17yze31bh8r4\/dBWLrF7Ur5uEOD5FZOt7tbNnX9h2myVItAGAhUTmDYsrdwcSVzKRPJ2uvPnz7uNjY0R8VC4cuVKNsTW1lZW8uXll1+mcFZiXL58Oevrf6Kt3+f69Rvu2rVre3Tz5g26u1u3bmXl9jAJoUK8tfm+cWPQJ9aOz8bKi7m1tXN9W0fIogs2+8n+dGEtRWsI13r16lVuK6ljBNjns2fP3v3gTN7+a+K5xnKff\/559+3vfIeqJAKtIdD7BGbcqy7+Ll64cMGdOXPGra2tjejo0aPu8OHDWejiYDEr+bJ\/caduJb7V1dWs75EjRzAz+X2WV5Yd\/3JoKP51W4IPHDhAMfKvxlrbwsLOVvKvpIb9sS0ur71MjF3f1hGy6ILNfnZ5ff4ehWs9dOhQdn\/pS7cIkMDwAZSxtwTzVmBWe2h1zb300ktUs881oY+vrEFf6iGgUWojsPNdr7bhmhuIV1JIRkzYNht82JQmbNopQx\/+UCdOnHDHjh1zJAC+\/G\/8C4N7OPftJhRWMp7fDxv5fQaDgVscJj6h8BM72B1\/3759mG6wOHCDYR+Mffvu+cL+2BZHH+yYxsXQtrC7Jn8dXavbfnZtXbH1hGvlnuBekrpJIPqW4N23Ah84eN\/dRfOqjL1CYyW+uwGqiEAiBBYSmUct0yAZMfkD4sOmNGGbYj5rUykCIiACHSJQuJRxr9QUdlaACMyRQKcSmDly06VEQAREoJMExr1S08kFa1GtJaAEprVb19zE\/d+Nx+rNzUxXTp6AJigCIiACNRFQAlMTyD4Nw+\/D7XfjsVL\/wFmf7gatVQREQASaIaAEphnurb5q7HfkT5171iHe1cA7HhJdoKYlAiIgAiLQEQJKYDqykfNcRvR35A8fd9k\/crb7roZ5zkfXEgEREAER6B8BJTDz3HNdSwREQAREQAREoBYCSmBqwahBREAEREAEREAEZkUgNq4SmBgV+URABERABERABJImoAQm6e3R5ERABERABJonoBmkSEAJTIq7ojmJgAiIgAiIgAiMJaAEZiweNYqACIhA8wQ0AxEQgb0ElMDsZTIzj31q7cwuoIFFQAREQAREoCcElMDMeKNf3nr57hXsE2wpzfmnf\/qnVlUpAokS0LREQAREID0CSmBmvCcvv3wvgbFPsOXTau2yr7p\/1aoqRUAEREAEREAEShJQAlMSVB1hdz\/B1vu02uX7Xl3H0J0eQ4sTAREQAREQgZCAEpiQiGwREAEREAEREIHkCSiBKdwiBYiACIiACIiACKRGQAlMajui+YiACIiACLSGgL27NFa2ZhGzmuiMx1UCM2PAfR0+dpjN11cmWrcIiED3CPCu0pMnT7qY1tfXHc+97q06jRUpgUljHzo3Cx3qzm2pFiQCbSMwl\/nau0ufOves88W7TS9evDiXOfT1Ikpg+rrzM163DvWMAWt4ERCBJAjcfXfpw8fdmi\/v3aZJTLSDk1AC08FNTWFJOtQp7ILm0CgBXVwERGCmBJTAzBSvBhcBERABERABEZgFASUws6CqMWdOgD+MK9LMJ5H2BTS7HhEYdxZ6hCHJpY7bG9qSnHRLJqUEZkYb5f8bSDO6RG+H5dCfPXs2+lf\/\/jsB9A6A3t4ivVp40XngD+p7BSSxxcLffy6FdT2nqm+YEpjq7LKem5ub7nOf+1xW9\/9hxj\/78z\/LfH\/xl3+Rlb37MsMF88Dmr\/vz\/lCYdwLoHQAz3AANPVcC3O9FGnceOAtznbAuNkJg2udU0d7TPnLBHhlKYKbcbBKYr3\/969ko\/j\/MePj1b8h8B199f1bqyygBDt04jUbHrdw\/FOadAHoHQByavK0iwBkperWRn\/BZVO550FkAT2PK3ZcSz6ky+88rOn19FaerCUwjN+vyfa++e939ywez+uLSclbqyygBHrocvDxxIL\/85S9nHwLFIfY1OpIsEZgNAf+ey6vXceW8sc0\/7tUVe7WxjnlojPQIcA+U2X9i0pv97GekBGb2jHWFCIEyL6vmJTn4I0PKJQK1EeAbR9ErHyTfJNrEVr0wfcddx+71B\/hpPU96haUq\/tb0m+\/+twaLUwIz3KuHHnrImYam\/p8DgTIHMi\/JmeR3+nyDyFMdy8wb2\/fXcR2NMTkBO9OUk\/Zm\/\/ipNu8etFc+iCHWxK+UkdlF1yWOMfKuM8m9XnQttYtA1wj0PoHh4Xbp0iVnwu7aJtexnhs3brgXNl6oY6jSY+QmORP8xMlPsPykHNNP\/8zPZ7+i8ifENx\/+KJvS98fqfPMZ99OzXXPan9Jj1w59zKVIYR\/WWHatYd\/Ubc6xnWlK7Cpzzr0HeTVk9z7077EnnnjCnT592lGy\/2X3Pvc6u9eoMvdZ9Pnudy+5W7duzmLou2M2UeH59u1vf9tdv369icvP9JpdPue9T2DK3jl53xz8\/q+88spd0+rb29t3fVc2vut+8BeXHIfFnBaHbe3E+LL4mzdvEeasD\/HWZr7r1667l156aY8sLq+dPuNiONgbL2xk1686RtE1aEc2j2vXrrmYskkMv9BGfEzD5uz\/R9f\/pfupXz2\/R\/xk+62v\/UmWwPh7y2H\/\/Oc\/v8fvx\/h1fnrOuwbX5TrE+H1mUS+bSPl\/VxSuNQPWsy95e2EYuMfyZDH+\/v+tf3rOLf\/E+xxlmb23MYquMaszZ2ftle17zy6eK\/7zh7rF\/fk3\/4+7eWMngbl9+5W7zyLq26\/sPOvsOYXPnkvmY73mG3edWBvzQDYXG8e\/DnWbxyTMeL6RwLAPPE\/sGpOMQT9fZcaAByq6D8vMI28MO+dcp2tSAlOwow8++KA7ceKE83\/K4icrE\/7B\/Wvu9W95p1sdvOL+3ptXM1l97eCBzH7za17lvvRbv+a+8G9+KSuxiSWOOtOwdmJ84af94u\/+lnvt\/fdn16EPfmS+v\/nmt7gv\/dFF94UvfGGPvvzV\/+v2v+XR3Hb6jIv50pe+5BZWDk01RtE1aEc2jz\/8oz92f\/AHf7BH+FkLJfEx0UbMt65uua98+y\/3CD\/7xv7ZXlJiw5oSe5yIIZaxYtfAR1vsOuPGrdJGksQ3zjwt\/fhPuT\/5G\/MF2AAACEJJREFUzl+O3Mc2f0qu+elPf5rl9EL55\/pk9vlCMGHfuI9i9yA+2sJ77Jt\/9f\/c4P43OMoye190HbvGl3LONfe+nZe8mHHttPHsWnx5y732yBHHs4Rniv\/8oY6PG+PmH\/8P90e\/84ksbvvaXzt341r2fKO+391xMLPnFD7aGdN89x95jRvc3nL2\/GJsX3YdSt\/v12mjP89OnqF2HaszD9aUxyPGjOcb66OMteMLBTv2P+86Re2M94fDZxzMuA84g6Hw7xs+d79UsP9FY\/A9jHueNXZJSmAKdpNNv3Dhgnvuuedy9bu\/\/R\/cb33i19w7fuXX3Znf+HQmq1v5G\/\/pMyP9sYmlnfq48f22\/\/jbv51dx+9jvl\/\/jU+4z7z\/p6L6z7\/8D9znPvHRaJv1KYopamecopii9nmOwb75bKvWmXOeWG9d1yma32f\/1SmXp\/967kOuaB4\/+7M\/W3AautNc9lzn7St+9nbcmaK9iDl7SgzjxcQY465Bn6KYce208exa+6WPu3d+5DcdzxLmVCTi1s786+xZxHPM6qyFvn47dfP9jX\/x77M+\/vOLtklFf56d\/rX9OmuCTZ5Y9ziuRe2MWxRT1G5jGLM8Br\/3X36n8LldNAbfw7pzeu+tRAnMPRa5NR52jz32mJPEYNb3QJPjc5\/nHoIONrDeJnnr2nqezOse4F7v4BHWu5DsD\/z4Iz+E3cWN1ppEoE8EOMecZxN2n9avtYpAHwjoFZjhLvNwMw3NHv+vpYtAdwjYmabszqq0EhEQASOgBMZIVCztJzzKikMk0401+PInNqnf75tKnTXE5oLf5Lebj7KM349psh7Ol7ng84XPNKnf+qnMJ+AzpZ4f2Z4W1mFqz6zHz9TWY+X46Ha0spbYTPGbYu1t9CWVwLQNIDcDP92ZsNu2hnC+thZKa2Nd2CZs2ijNR4mNP0XlzQ0\/czdhM39K81Fij\/PTloJsnrG5sA6TtRNvPkps2iixTdj4pfIEjB1l+V5pRrL\/rMOEneZMJ5+VrYly8t5p9cjbF\/ysz4Sd1syrzUYJTDVune3FjY26tkAObtfWFFvPuHWyryjWT776CcAa1T+yRqyTAHuE6hyzgbGyS447\/1lAx74ogenYhk67HA4A6sqBnpZHl\/qzr0h7W9+uwjKUjQ5rRLv5VKZHgD1C2qf09qZoRkpgigj1qJ1D3KPl9mqp2tvZbDdcQ3ElfJS9UUsXqn1q6cbtTlsJzC4IFS77By3FoZsE9NPlfPdVvOfLu+rVtE9VyaXRTwnMFPtA9s4BMGFPMVzjXZl\/bC2+n3ZsJkuJbcLG3yYxZ5s\/JTbzp8Q2YY\/z05aymH+4Fubr+2nHHuenLUElNyU4whNRT26CE06INbAWE\/aEQyQZzjq6tqYYaH+drBc7Ftc2nxKYKXeMG8E05VBJdM9bi\/kp\/Ylim3x\/inXmGZsXfpPfbj7KMn4\/psl6OF+bC35ktpX4TOajNB8ltjQZAbihyXqlG81aTOnOcvKZdW1NrCdGAb8p1t5GnxKYNu6a5pwWAc1GBERABERg7gSUwMwduS4oAiIgAiIgAiIwLQElMNMSbL7\/XGfA709jF8zz+7EWY6W1FdkWF5axfvhMYXyeTXxem\/wi0EYCdd3TjONrHAvi\/PbQ9ttmXa9y7Sp9Zr0OjT+egBKY8XzUGiEQHvTQjnSp5Koyrv2Ol7JK\/0oTVScR6DABzpKpLWeK+dqWtGXONl+V5QlMn8CUv5YiRaA2AjyU\/IdUbGDaiYu1+b6ycX4f1UVABO4R4Jxxju552ldj\/qyjfTPv74yVwPR37yuv3D\/oHHhsfzB8Jt9vdeJpx6YssomrQ1zLVMd4GkME2kbA7n9Kf+7Yvvy2Oup5Y\/t+6rFrhX6z\/dLq1t\/ssKQdnwm7Sena0xFQAjMdP\/UOCPBgICExYQchpUz6E2gl9WnFWKaq85p2DuovAk0R4J63+58Sm7lQYiNsK6kj2k1hG+1Foi\/9TNj0oTQfNnXKSeSPQT3sa2NaSQx1E3bYR3Z7CCiBac9eaaZTEuBhZZpyKHUXgQ4QuLeEcefCvtlT3utRT23cdctcYdI5Ec81bWxsq6tsHwElMO3bsyRmzMHnQUCZxIQKJmFzZb6oIFzNItArApwJ0zwXbteknNd1uRbPAzSva+o6syGgBGY2XDVqAQF7iFASSskDhRK7SMQRPy6OduLGxdBWNo5YqT4CGikdApwBU5VZcc7oP2lf+pjK9CW2TFxejPVnvshs4qnjoy61g4ASmHbsU5KzjB12fDwITNhVJ09fxpmkP\/Em+ltf6uanNL9KEegqAe5zE2sMzwA2fkTdRB98dYlxGdOEbWNTN9Fufr+knTZE3W8rU6cPfYm1OjbCxi+1k4ASmHbuW2Ozzjvwvp+6yZ8ovklsYsM++Ey08RDybXwm81tp\/p3yUuamP3Zm6IsIdIQA97QvW1aej3NgIsaPt3pRST\/GsDhsv46NfB\/xJr\/NYqykDWGHJT5k\/rAe2sSZaEPMAR91qT0ElMC0Z6800wiBaR860\/aPTEkuEWgdAc6BaZrJM8Yk\/Yk3TdKv7ljmUPeYGm\/2BJTAzJ5x9ApyioAIiIAIiIAIVCegBKY6O\/UUAREQAREQARGYL4G7V1MCcxeFKiIgAiIgAiIgAm0hoASmLTuleYqACIiACDRPQDNIhoASmGS2QhMRAREQAREQAREoS0AJTFlSihMBERCB5gloBiIgArsElMDsglAhAiIgAiIgAiLQHgJKYNqzV5qpCDRPQDMQAREQgUQIKIFJZCM0DREQAREQAREQgfIElMCUZ6XI5gloBiIgAiIgAiKQEfj\/AAAA\/\/9bL5R1AAAABklEQVQDAGS8jTf48k9HAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:29e40255]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  --- R05 | Section 10: Save Checkpoint and Summary  [Research L4] ---\n","truncated":false}}
%---
%[output:8b43e306]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  Checkpoint saved -> result\/r05_checkpoint.mat\n","truncated":false}}
%---
%[output:42b3a17f]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]    Load it in R06: load(\"result\/r05_checkpoint.mat\")\n","truncated":false}}
%---
%[output:68f54059]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  === R05 summary ===\n","truncated":false}}
%---
%[output:6690e9a4]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  Corpus:         500 valid FDA drug SMILES molecules (trained on 500 molecules after augmentation)\n","truncated":false}}
%---
%[output:93057c3d]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  Vocabulary:     37 characters  |  maximum sequence length: 100\n","truncated":false}}
%---
%[output:26ee11b6]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  Loss plateau:   val=2.6101 (epoch 70+)  --  random baseline=3.6109  (perplexity=13.6)\n","truncated":false}}
%---
%[output:47048257]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  --- Generation metrics (N=300 each; binomial SE~1.7%)\n","truncated":false}}
%---
%[output:9070212c]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  Markov model:   validity=9.0%  diversity=59.3%  novelty=100.0%\n","truncated":false}}
%---
%[output:3715741f]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  LSTM model:     validity=5.3%  diversity=68.8%  novelty=100.0%\n","truncated":false}}
%---
%[output:1d890dba]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  Warning: at N=300 the validity gap is not statistically significant (p~0.10)\n","truncated":false}}
%---
%[output:96fe50b1]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]    --> The loss plateau is the reliable evidence. The validity numbers are only a reference.\n","truncated":false}}
%---
%[output:31f7bc85]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  Architecture:   LSTM(128) -> Dropout(0.30) -> FC(37) -> Softmax\n","truncated":false}}
%---
%[output:3bbd9097]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  Parameters:     79621  (overparameterized for 18000 training tokens)\n","truncated":false}}
%---
%[output:28592cb2]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  ---\n","truncated":false}}
%---
%[output:80fdc894]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]  Key lessons:\n","truncated":false}}
%---
%[output:5a709bc2]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]    1. Main evidence: the val loss plateaus early -- an LSTM cannot learn the SMILES grammar from a few hundred molecules\n","truncated":false}}
%---
%[output:901ddd11]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]       (a data-scale bottleneck, not the number of epochs. Not a bug in the code)\n","truncated":false}}
%---
%[output:5b92ca0c]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]    2. The validity gap (Markov vs LSTM) is a reference but is not statistically significant at N=300\n","truncated":false}}
%---
%[output:5c5a0fd2]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]       Judge by the loss curve, not by the validity numbers\n","truncated":false}}
%---
%[output:9f4216e5]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]    3. Inductive bias (Markov: local transitions) outweighs expressiveness at a small N\n","truncated":false}}
%---
%[output:3e3ce744]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]    4. Production models (REINVENT, MolGPT) use 10^6-10^7 molecules\n","truncated":false}}
%---
%[output:3ec8fa61]
%   data: {"dataType":"text","outputData":{"text":"[16:37:30][INFO]    5. Next step -> R06: explore reward-driven improvement with REINFORCE fine-tuning\n","truncated":false}}
%---
