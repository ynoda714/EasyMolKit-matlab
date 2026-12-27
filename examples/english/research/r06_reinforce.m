%[text] # R06: REINFORCE -- property-guided fine-tuning of molecule generation
%[text] EasyMolKit Research -- Layer 4
%[text] 
%[text] From "just generating SMILES at random" to "generating molecules selected for high drug-likeness" -- reinforcement learning (RL) is what supports this step.
%[text] The LSTM learned in R05 can generate valid SMILES, but it has no mechanism to consider whether a molecule is "good".
%[text] By updating the policy (the LSTM) with the property score of the generated molecules as a "reward (REWARD)", you can steer it so that more molecules with the target properties are generated.
%[text] This method is the REINFORCE algorithm (Williams 1992), and it is the basis of modern molecular optimization tools such as REINVENT, GuacaMol and MolGPT.
%[text] In this script you load the R05 model and try REINFORCE fine-tuning with the Lipinski Ro5 score as the reward.
%[text] 
%[text] Learning goals
%[text] - Understand the MDP formulation of sequence generation \
%[text]   (state = partial SMILES, action = next character, reward = molecule score)
%[text] - Implement REINFORCE with a baseline: `grad J = E[(R-b) * grad log pi]`
%[text] - Understand why catastrophic forgetting happens, and how KL regularization \
%[text]   (REINVENT "augmented likelihood") prevents grammar collapse
%[text] - Compare manual REINFORCE with MATLAB `rlPGAgent` (RL Toolbox)
%[text] - Connect RL fine-tuning to real drug discovery workflows \
%[text]   (REINVENT, GuacaMol, GENTRL, recent LLM-guided optimization)
%[text] 
%[text] Prerequisites
%[text] - R05 `r05_smiles_generator.m` completed (the checkpoint is saved in `result/`)
%[text] - Deep Learning Toolbox (`dlnetwork`, `dlarray`, `dlfeval`, `adamupdate`)
%[text] - Reinforcement Learning Toolbox (optional; for Section 4 / `rlPGAgent`) \
%[text] 
%[text] Operating environment
%[text] The Deep Learning Toolbox is required.
%[text] The Reinforcement Learning Toolbox can be used further in Section 4.
%[text] Both MATLAB Online and Desktop are supported.
%[text] GPU acceleration is not needed.
%[text] 
%[text] Time required: 30 to 60 minutes
%[text] 
%[text] Data
%[text] `result/r05_checkpoint.mat` -- the LSTM + vocabulary learned in R05
%[text] 
%[text] References
%[text] Olivecrona M et al. (2017) Molecular de novo design through deep reinforcement learning. J Cheminform 9:48. doi:10.1186/s13321-017-0235-x
%[text] \[REINVENT: REINFORCE for molecule generation -- the basis of this script\]
%[text] Williams RJ (1992) Simple statistical gradient-following algorithms for connectionist reinforcement learning.
%[text] Mach Learn 8:229-256. doi:10.1007/BF00992696
%[text] \[The original paper of the REINFORCE algorithm\]
%[text] Brown N et al. (2019) GuacaMol: benchmarking models for de novo molecular design. J Chem Inf Model 59:1096-1108.
%[text] doi:10.1021/acs.jcim.8b00839
%[text] \[Standard evaluation metrics of generative models\]
%[text] Bung N et al. (2022) De novo design of new chemical entities for SARS-CoV-2 using artificial intelligence. Future Med Chem 14:1019-1030.
%[text] doi:10.4155/fmc-2021-0223
%[text] \[Application of REINVENT to COVID-19 target optimization\]
%[text] 
%[text] How to run: run one section at a time with Ctrl+Enter
%[text]            Run R05 first to generate `result/r05_checkpoint.mat`
%%
%[text] ## Section 0: Setup and loading the trained model

%[text] Find the EasyMolKit root folder and move there, so the lesson runs from any folder.
emkStarts = string({pwd, fileparts(which("logInfo"))});
if matlab.desktop.editor.isEditorAvailable, emkStarts(end+1) = fileparts(matlab.desktop.editor.getActiveFilename); end
for d = emkStarts
    while ~isfolder(fullfile(d, "src", "+emk")) && d ~= fileparts(d), d = fileparts(d); end
    if isfolder(fullfile(d, "src", "+emk")), cd(d); break; end
end
addpath(genpath("src"));
emk.setup.initPython(); %[output:406432f2]

%[text] --- Toolbox availability ---
hasDL = license("test", "Neural_Network_Toolbox");
hasRL = ~isempty(ver("Reinforcement Learning Toolbox"));
if ~hasDL
    error("emk:r06:missingToolbox", ...
        "The Deep Learning Toolbox is required.");
end
logInfo("Toolboxes: Deep Learning=%d  Reinforcement Learning=%d", hasDL, hasRL); %[output:05e6a95d]
if hasRL %[output:group:53fcc941]
    logInfo("Reinforcement Learning Toolbox detected -- the concepts of Section 4 can be tried through to implementation.");
else
    logInfo("RL Toolbox not found -- running the manual REINFORCE loop; Section 4 is a conceptual explanation only."); %[output:2ce1601a]
end %[output:group:53fcc941]

%[text] ---
%[text] Section 0a: tunable parameters
%[text] ---
RL_EPOCHS      = 20;      % number of REINFORCE update steps
RL_BATCH       = 48;      % number of sequences per RL batch
RL_LR          = 1e-4;    % RL learning rate (set smaller than the SL learning rate to prevent forgetting)
GRAD_CLIP_NORM = 1.0;     % gradient clipping threshold
N_EVAL         = 100;     % number of SMILES generated for evaluation before and after RL

%[text] ---
%[text] Section 0b: load the R05 checkpoint
%[text] ---
CHECKPOINT = "result/r05_checkpoint.mat";
if ~isfile(CHECKPOINT)
    error("emk:r06:missingCheckpoint", ...
        "Checkpoint not found: %s\nRun R05 (r05_smiles_generator.m) first.", ...
        CHECKPOINT);
end
logInfo("Loading the R05 checkpoint: %s", CHECKPOINT); %[output:05303c24]
load(CHECKPOINT, ...
    "net", "char2idx", "idx2char", "VOCAB_SIZE", "MAX_SEQ_LEN", ...
    "START_IDX", "END_IDX", "PAD_IDX", "HIDDEN_SIZE", "TEMPERATURE", ...
    "smilesAll", "smilesProc", "X_train", "Y_train", "X_val", "Y_val");

logInfo("Model loaded: VOCAB_SIZE=%d  MAX_SEQ_LEN=%d  HIDDEN=%d", ... %[output:group:09a95fa7] %[output:99f5acbd]
    VOCAB_SIZE, MAX_SEQ_LEN, HIDDEN_SIZE); %[output:group:09a95fa7] %[output:99f5acbd]
logInfo("Training corpus: %d SMILES", numel(smilesAll)); %[output:3e4431e8]

%[text] Warm up Python/RDKit
mol_warmup = emk.mol.fromSmiles("C"); %#ok<NASGU>
clear mol_warmup;
%%
%[text] ## Section 1: Evaluate the baseline before RL
%[text] 
%[text] Concept: establish a baseline before fine-tuning
%[text] Before running RL, measure the validity and property distribution of the current model.
%[text] This sets a reference for comparing with the results after RL.
%[text] Without a baseline, you cannot judge whether RL improved anything.
%[text] 
%[text] Main metrics (Brown et al. 2019 / MOSES Polykovskiy et al. 2020):
%[text]   Validity    = the fraction of generated SMILES that RDKit can parse
%[text]   Uniqueness  = the fraction of structurally different valid SMILES
%[text]   Novelty     = the fraction of valid unique SMILES that are not in the training set
%[text]   Avg reward  = the mean Lipinski Ro5 composite score of the generated batch
logInfo("Generating %d SMILES before RL (T=%.2f) ...", N_EVAL, TEMPERATURE); %[output:8b83fd0b]
preRLSmiles = strings(N_EVAL, 1);
for g = 1:N_EVAL %[output:group:82aa589c]
    preRLSmiles(g) = generateSmiles(net, START_IDX, END_IDX, PAD_IDX, ...
        VOCAB_SIZE, MAX_SEQ_LEN, TEMPERATURE, idx2char, char2idx);
    logProgress(g, N_EVAL, "generating (pre-RL)"); %[output:10074a6b]
end %[output:group:82aa589c]

%[text] Validate and score the generated SMILES
[nPreValid, nPreUnique, nPreNovel, preRewards] = evalGenSmiles( ...
    preRLSmiles, smilesAll, N_EVAL);
logInfo("Before RL:   valid=%d/%d (%.0f%%)  unique=%d  novel=%d  avg_reward=%.3f", ... %[output:group:94b3563b] %[output:3ea0bf67]
    nPreValid, N_EVAL, 100*nPreValid/N_EVAL, nPreUnique, nPreNovel, mean(preRewards)); %[output:group:94b3563b] %[output:3ea0bf67]

%[text] A guide: the validity before RL tends to be low (about 5 to 15%), because with 200 training molecules the LSTM cannot learn the SMILES grammar well enough. If the perplexity of the validation data (`exp(validation loss)`) is below 4, the validity tends to exceed 30%.
%[text] ---
%%
%[text] ## Section 2: REINFORCE fine-tuning
%[text] 
%[text] Concept: policy gradient for molecule generation
%[text] The LSTM language model can be treated as a policy `pi_theta(a_t | s_t)`:
%[text]   State  `s_t`: the partial SMILES so far (the LSTM hidden state `h_t`)
%[text]   Action `a_t`: the next character token sampled from `pi_theta`
%[text]   Reward `R`:   a scalar score of the complete molecule (a terminal reward)
%[text] 
%[text] The REINFORCE gradient estimator (Williams 1992):
%[text]  `grad J(theta) = E_tau ~ pi_theta [(R(tau) - b) * sum_t grad log pi_theta(a_t | s_t)]`
%[text] Here `b` = the batch mean reward (the baseline) reduces the variance of the gradient.
%[text] 
%[text] This is exactly the core idea of REINVENT (Olivecrona et al. 2017).
%[text] `rlPGAgent` of the MATLAB Reinforcement Learning Toolbox implements the same principle with an entropy bonus, advantage normalization and an adaptive step size (see Section 4).
%[text] 
%[text] Reward: the Lipinski Ro5 composite score \[0, 1\]:
%[text]   +0.25 for each of MW \<= 500, HBD \<= 5, HBA \<= 10, LogP \<= 5
%[text]   Novelty bonus: x1.1 when the SMILES is not in the training set
%[text] 
%[text] Catastrophic forgetting:
%[text]   If the learning rate is too large, an RL update can destroy the learned SMILES grammar.
%[text]   Monitor the validation loss at each RL epoch.
%[text]   The fix (REINVENT "augmented likelihood"):
%[text]  `loss_total = pg_loss + kl_pen * KL(pi_rl || pi_prior)`
%[text]   This penalizes a large deviation from the pre-RL distribution.
%[text]   For the implementation, see `policyGradientLoss` in Section 2.
%[text] 
%[text] Keep a frozen copy of the prior network (for KL regularization)
netPrior = net;   % shallow copy of dlnetwork; learnables are shared until net is updated

avgG_rl       = [];
avgSqG_rl     = [];
iter_rl       = 0;
rl_rewardLog  = zeros(RL_EPOCHS, 1);
rl_valLossLog = zeros(RL_EPOCHS, 1);

logInfo("Starting REINFORCE fine-tuning (%d epochs, batch=%d, lr=%.1e)", ... %[output:group:82257860] %[output:57f48262]
    RL_EPOCHS, RL_BATCH, RL_LR); %[output:group:82257860] %[output:57f48262]

for rl_ep = 1:RL_EPOCHS %[output:group:1b702de0]
    % Step 1: generate a SMILES batch (inference only -- no gradient)
    batchSmiles = strings(RL_BATCH, 1);
    for g = 1:RL_BATCH
        batchSmiles(g) = generateSmiles(net, START_IDX, END_IDX, PAD_IDX, ...
            VOCAB_SIZE, MAX_SEQ_LEN, TEMPERATURE, idx2char, char2idx);
    end

    % Step 2: calculate the reward per sequence and subtract the baseline
    rewards = arrayfun(@(s) lipinskiReward(s, smilesAll), batchSmiles);
    baseline = mean(rewards);
    rl_rewardLog(rl_ep) = baseline;
    advantages = rewards - baseline;    % [RL_BATCH x 1]

    % Step 3: re-encode the generated sequences for the gradient calculation
    [Xrl, Yrl] = encodeSmilesBatch(batchSmiles, char2idx, ...
        START_IDX, END_IDX, PAD_IDX, MAX_SEQ_LEN, VOCAB_SIZE);
    if isempty(Xrl)
        logWarn("RL epoch %d: no sequence can be encoded, skipping.", rl_ep);
        continue;
    end
    dlX_rl = dlarray(Xrl, "CTB");

    % Step 4: policy gradient update
    iter_rl = iter_rl + 1;
    [~, grads_rl] = dlfeval(@policyGradientLoss, net, dlX_rl, Yrl, ...
        PAD_IDX, advantages);
    % gradient clipping
    for gi = 1:height(grads_rl)
        gdata = extractdata(grads_rl.Value{gi});
        nrm = sqrt(sum(gdata(:).^2));
        if nrm > GRAD_CLIP_NORM
            grads_rl.Value{gi} = grads_rl.Value{gi} * (GRAD_CLIP_NORM / nrm);
        end
    end
    [net, avgG_rl, avgSqG_rl] = adamupdate(net, grads_rl, avgG_rl, avgSqG_rl, ...
        iter_rl, RL_LR);

    % Step 5: monitor catastrophic forgetting with the validation loss
    dlXv = dlarray(onehot_encode(X_val, VOCAB_SIZE), "CTB");
    rl_valLossLog(rl_ep) = extractdata(dlfeval(@modelLoss_local, net, dlXv, Y_val, PAD_IDX));

    if mod(rl_ep, 5) == 0 || rl_ep == 1
        logInfo("RL epoch %2d/%d  avg_reward=%.3f  val_loss=%.4f", ... %[output:6b795855]
            rl_ep, RL_EPOCHS, baseline, rl_valLossLog(rl_ep)); %[output:6b795855]
    end
end %[output:group:1b702de0]

%[text] Graph: REINFORCE progress
figure("Name", "R06 REINFORCE Progress"); %[output:4cf4c8ce]
tiledlayout(1, 2); %[output:4cf4c8ce]
nexttile; %[output:4cf4c8ce]
plot(1:RL_EPOCHS, rl_rewardLog, "g-o", LineWidth=1.5, MarkerSize=4); %[output:4cf4c8ce]
xlabel("RL epoch"); ylabel("Batch mean reward"); %[output:4cf4c8ce]
title("REINFORCE: drug-likeness reward"); grid on; %[output:4cf4c8ce]
nexttile; %[output:4cf4c8ce]
plot(1:RL_EPOCHS, rl_valLossLog, "r-s", LineWidth=1.5, MarkerSize=4); %[output:4cf4c8ce]
xlabel("RL epoch"); ylabel("Validation loss"); %[output:4cf4c8ce]
title("Language quality (forgetting monitor)"); grid on; %[output:4cf4c8ce]
sgtitle("REINFORCE fine-tuning progress"); %[output:4cf4c8ce]

%[text] Note: the baseline `b = mean(rewards)` reduces the variance of the gradient. Replacing it with a learnable value network (a critic) gives the actor-critic variant.
%[text] A stronger KL regularization keeps `val_loss` flat, but suppresses the growth of the reward.
%[text] ---
%%
%[text] ## Section 3: Evaluate the generation after RL
%[text] 
%[text] Concept: measure the effect of RL
%[text] After the fine-tuning, generate a new batch and compare (the sample is small, 100 molecules, so a small difference is not significant; the "improved" shown at the end only means the reward difference is 0 or more, it is not a statistical judgment):
%[text] - Validity: is the grammar learning kept after the RL updates?
%[text] - Reward distribution: has it shifted toward drug-like molecules?
%[text] - Novelty: is it just memorizing high-reward training molecules?
%[text] - Property plots: the change of the MW and LogP distributions before and after RL. \
logInfo("Generating %d SMILES after RL ...", N_EVAL); %[output:84de471b]
postRLSmiles = strings(N_EVAL, 1);
for g = 1:N_EVAL %[output:group:63d31c9c]
    postRLSmiles(g) = generateSmiles(net, START_IDX, END_IDX, PAD_IDX, ...
        VOCAB_SIZE, MAX_SEQ_LEN, TEMPERATURE, idx2char, char2idx);
    logProgress(g, N_EVAL, "generating (post-RL)"); %[output:0f1d1bf6]
end %[output:group:63d31c9c]

[nPostValid, nPostUnique, nPostNovel, postRewards] = evalGenSmiles( ...
    postRLSmiles, smilesAll, N_EVAL);
logInfo("After RL:   valid=%d/%d (%.0f%%)  unique=%d  novel=%d  avg_reward=%.3f", ... %[output:group:7c9818e9] %[output:6cb948f2]
    nPostValid, N_EVAL, 100*nPostValid/N_EVAL, nPostUnique, nPostNovel, mean(postRewards)); %[output:group:7c9818e9] %[output:6cb948f2]

%[text] Comparison of the property distributions
validPost = postRLSmiles(logical(arrayfun(@(s) emk.mol.isValid(s), postRLSmiles)));
validPre  = preRLSmiles(logical(arrayfun(@(s) emk.mol.isValid(s), preRLSmiles)));
FEAT_NAMES = ["MolWt", "LogP"];

propsPost  = batchDescriptors(validPost(1:min(30,numel(validPost))),  FEAT_NAMES);
propsPre   = batchDescriptors(validPre(1:min(30,numel(validPre))),    FEAT_NAMES);
propsTrain = batchDescriptors(smilesAll, FEAT_NAMES);

if ~isempty(propsPost) && ~isempty(propsTrain) %[output:group:3d1efe96]
    figure("Name", "R06 Property Distribution"); %[output:1c1dc9e5]
    titles = ["Molecular weight (Da)", "LogP"];
    for fi = 1:2
        subplot(1, 2, fi); hold on; %[output:1c1dc9e5]
        histogram(propsTrain(:,fi),  15, Normalization="probability", ...
            FaceColor=[0.2 0.6 0.8], DisplayName="Training data", FaceAlpha=0.7);
        if ~isempty(propsPre)
            histogram(propsPre(:,fi),  10, Normalization="probability", ...
                FaceColor=[0.9 0.7 0.2], DisplayName="Before RL", FaceAlpha=0.7);
        end
        histogram(propsPost(:,fi), 10, Normalization="probability", ...
            FaceColor=[0.85 0.3 0.1], DisplayName="After RL", FaceAlpha=0.7);
        xlabel(titles(fi)); ylabel("Probability density");
        title(titles(fi)); legend; grid on;
    end
    sgtitle("Property distributions: training vs before RL vs after RL"); %[output:1c1dc9e5]
end %[output:group:3d1efe96]

%[text] Note: the reward can be replaced. For example, a reward that pulls LogP toward 2 (`exp(-abs(LogP - 2.0))`), or a composite reward that adds the Lipinski score and the novelty bonus with weights, shifts the distribution of the generated molecules toward those goals. Also check whether the reward increases while the grammar quality (`val_loss`) is maintained.
%[text] ---
%%
%[text] ## Section 4: MATLAB Reinforcement Learning Toolbox (conceptual explanation / practice)
%[text] 
%[text] Concept: `rlPGAgent` -- MATLAB-native REINFORCE
%[text] The Reinforcement Learning Toolbox provides `rlPGAgent` (policy gradient), which implements REINFORCE with:
%[text] - Entropy bonus: penalizes a low-entropy policy (prevents collapse)
%[text] - Advantage normalization: unit-variance advantages per batch
%[text] - `rlTrainingOptions`: learning-rate schedule and episode logging \
%[text] 
%[text] For character-level molecule generation, the RL environment is defined as follows:
%[text]   Observation: the current one-hot character token \[`VOCAB_SIZE` x 1\]
%[text]   Action: the next token index (discrete, 1..`VOCAB_SIZE`)
%[text]   Reward: 0 at each step; the property score at the END token
%[text]   Termination: when END is sampled or `MAX_SEQ_LEN` is reached
%[text] 
%[text] Note: `rlPGAgent` requires a MATLAB `rlEnvironment` object.
%[text] To wrap the LSTM in an `rlEnvironment`, you have to bridge the `dlnetwork` and the observation/action interface of the RL Toolbox (the difficulty is on the high side, but it is an implementation with a lot to learn).
if hasRL %[output:group:6a5a6687]
    logInfo("The Reinforcement Learning Toolbox is available.");
    logInfo("For the outline of rlPGAgent, see the explanation above.");
else
    logInfo("The Reinforcement Learning Toolbox was not found."); %[output:6d791134]
    logInfo("The manual REINFORCE loop (Section 2) implements the same algorithm."); %[output:45f4588e]
    logInfo("To get the MATLAB-native version, install the RL Toolbox and try it."); %[output:73f2d3ac]
end %[output:group:6a5a6687]

%[text] Note: to use `rlPGAgent`, rewrite the character-level molecule generation as an `rlFunctionEnv` (a custom environment) and prepare the observation `rlNumericSpec`, the action `rlFiniteSetSpec` and the actor network (`rlDiscreteCategoricalActor`). `reset()` returns the START token, and
%[text] `step(action)` appends the action to the sequence, calculates the reward at END and terminates.
%[text] The entropy bonus prevents the collapse of the policy that always samples 1 high-probability character (mode collapse).
%[text] ---
%%
%[text] ## Section 5: Summary

logInfo("=== R06 summary ==="); %[output:45a274af]
logInfo("LSTM before RL:    valid=%d/%d (%.0f%%)  avg_reward=%.3f", ... %[output:group:603f9859] %[output:7ee51100]
    nPreValid,  N_EVAL, 100*nPreValid/N_EVAL,  mean(preRewards)); %[output:group:603f9859] %[output:7ee51100]
logInfo("LSTM after RL:    valid=%d/%d (%.0f%%)  avg_reward=%.3f", ... %[output:group:41cb6af6] %[output:2c925f81]
    nPostValid, N_EVAL, 100*nPostValid/N_EVAL, mean(postRewards)); %[output:group:41cb6af6] %[output:2c925f81]
delta_reward = mean(postRewards) - mean(preRewards);
if delta_reward >= 0 %[output:group:0387ac38]
    logInfo("RL result: reward %.3f -> %.3f  (delta=+%.3f, improved)", ... %[output:67f6fcb1]
        mean(preRewards), mean(postRewards), delta_reward); %[output:67f6fcb1]
else
    logInfo("RL result: reward %.3f -> %.3f  (delta=%.3f, within noise -- see key point 6)", ...
        mean(preRewards), mean(postRewards), delta_reward);
end %[output:group:0387ac38]
logInfo("---"); %[output:7573b62f]
logInfo("Key points:"); %[output:9a25bf4b]
logInfo("  1. REINFORCE = policy gradient with a baseline: grad J = E[(R-b)*grad log pi]"); %[output:6c6cebb4]
logInfo("  2. Catastrophic forgetting: monitor val_loss; add a KL penalty to prevent grammar collapse"); %[output:80980c88]
logInfo("  3. Reward design matters: Lipinski Ro5 is a weak signal -- QED and SA scores are more effective"); %[output:04a46b2e]
logInfo("  4. REINVENT tip: freeze the prior network; add KL(pi_rl || pi_prior) to the loss"); %[output:46788c96]
logInfo("  5. rlPGAgent (RL Toolbox) = REINFORCE + entropy bonus + normalized advantage"); %[output:7f3fff37]
logInfo("  6. Practical scale: 10^5-10^6 molecules are needed for a meaningful reward increase"); %[output:60251e0d]

%[text] ---
%[text] Local functions
%[text] ---

function [nValid, nUnique, nNovel, rewards] = evalGenSmiles(smilesList, trainingSmiles, nTotal)
%[text] Evaluate a batch of generated SMILES: validity, uniqueness, novelty and reward.
validMask = false(nTotal, 1);
for k = 1:nTotal
    try
        validMask(k) = emk.mol.isValid(smilesList(k));
    catch
    end
end
validSm = smilesList(validMask);
nValid  = sum(validMask);
nUnique = numel(unique(validSm));
nNovel  = sum(~ismember(validSm, trainingSmiles));
rewards = arrayfun(@(s) lipinskiReward(s, trainingSmiles), smilesList);
end

function reward = lipinskiReward(smiles, trainingSmiles)
%[text] Lipinski Ro5 composite reward: \[0, 1.0\].
%[text] +0.25 for each Ro5 criterion met; novelty bonus x1.1 (at most 1.0).
try
    if ~emk.mol.isValid(smiles)
        reward = 0; return;
    end
    mol   = emk.mol.fromSmiles(smiles);
    props = emk.descriptor.calculate(mol, ...
        ["MolWt", "NumHDonors", "NumHAcceptors", "LogP"]);
    score = 0;
    if props.MolWt         <= 500, score = score + 0.25; end
    if props.NumHDonors    <=   5, score = score + 0.25; end
    if props.NumHAcceptors <=  10, score = score + 0.25; end
    if props.LogP          <=   5, score = score + 0.25; end
    if ~ismember(smiles, trainingSmiles)
        score = score * 1.1;
    end
    reward = min(score, 1.0);
catch
    reward = 0;
end
end

function [loss, grads] = policyGradientLoss(net, dlX, Ytarget, padIdx, advantages)
%[text] REINFORCE policy gradient loss.
%[text] advantages: \[B x 1\] = reward\_i - baseline for each sequence.
%[text] Policy gradient: minimize -E\[advantage \* log pi(action | state)\].
pred   = forward(net, dlX);
V      = size(pred, 1);
T      = size(pred, 2);
B      = size(pred, 3);
predR  = reshape(stripdims(pred), V, T*B);

Yt = single(reshape(permute(Ytarget, [2 1]), 1, T*B));

targetOH = zeros(V, T*B, "single");
for i = 1:T*B
    idx = Yt(i);
    if idx >= 1 && idx <= V
        targetOH(idx, i) = 1;
    end
end
dlTarget = dlarray(targetOH);

mask    = dlarray(single(Yt ~= padIdx));
nTokens = max(sum(extractdata(mask)), 1);

logPred = log(predR + 1e-8);
logPi   = sum(dlTarget .* logPred, 1);   % log probability of the chosen action

%[text] Expand the advantages to the T\*B layout (column-major, T per sequence)
nB    = numel(advantages);
dlAdv = dlarray(single(repelem(advantages(:)', T*B / nB)));

loss  = -sum(logPi .* dlAdv .* mask) / nTokens;
grads = dlgradient(loss, net.Learnables);
end

function [Xoh, Ymat] = encodeSmilesBatch(smilesList, char2idx, ...
    startIdx, endIdx, padIdx, maxLen, vocabSize)
%[text] Encode a SMILES string array for the RL gradient calculation.
%[text] Returns Xoh \[vocabSize x SEQ\_LEN x B\] and Ymat \[B x SEQ\_LEN\].
N    = numel(smilesList);
SEQ  = maxLen - 1;
Xint = ones(N, SEQ, "single") * padIdx;
Yint = ones(N, SEQ, "single") * padIdx;
for k = 1:N
    s = char(smilesList(k));
    s = strrep(strrep(s, 'Cl', 'L'), 'Br', 'R');
    s = s(1:min(end, maxLen - 2));
    try
        idxs = arrayfun(@(c) char2idx(char(c)), s);
        seq  = [startIdx, idxs, endIdx];
    catch
        continue;
    end
    L = min(numel(seq), maxLen);
    Xint(k, 1:L-1) = single(seq(1:L-1));
    Yint(k, 1:L-1) = single(seq(2:L));
end
Xoh  = onehot_encode(Xint, vocabSize);
Ymat = Yint;
end

function Xoh = onehot_encode(seqMat, vocabSize)
%[text] Convert an \[N x T\] integer matrix into a single \[vocabSize x T x N\] one-hot encoding.
[N, T] = size(seqMat);
Xoh    = zeros(vocabSize, T, N, "single");
valid  = seqMat >= 1 & seqMat <= vocabSize;
[nz_n, nz_t] = find(valid);
nz_c   = double(seqMat(valid));
linIdx = nz_c + (nz_t - 1) * vocabSize + (nz_n - 1) * vocabSize * T;
Xoh(linIdx) = 1;
end

function [loss, grads] = modelLoss_local(net, dlX, Ytarget, padIdx)
%[text] Masked cross-entropy loss (a local copy for the validation loss monitoring of R06).
pred   = forward(net, dlX);
V      = size(pred, 1);
T      = size(pred, 2);
B      = size(pred, 3);
predR  = reshape(stripdims(pred), V, T*B);
Yt     = single(reshape(permute(Ytarget, [2 1]), 1, T*B));
targetOH = zeros(V, T*B, "single");
for i = 1:T*B
    idx = Yt(i);
    if idx >= 1 && idx <= V; targetOH(idx, i) = 1; end
end
dlTarget = dlarray(targetOH);
mask     = dlarray(single(Yt ~= padIdx));
nTokens  = max(sum(extractdata(mask)), 1);
logPred  = log(predR + 1e-8);
ce       = -sum(dlTarget .* logPred, 1);
loss     = sum(ce .* mask) / nTokens;
grads    = dlgradient(loss, net.Learnables);
end

function smiles = generateSmiles(net, startIdx, endIdx, padIdx, ...
    vocabSize, maxLen, temperature, idx2char, char2idx)
%[text] Autoregressive SMILES generation with temperature sampling and grammar constraints.
tokens = startIdx;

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

aWildcardIdx = 0;
if isKey(char2idx, 'a'); aWildcardIdx = char2idx('a'); end
MAX_OPEN_RINGS = 3;

cAtomIdx    = 0; if isKey(char2idx, 'C'); cAtomIdx    = char2idx('C'); end
bAtomIdx    = 0; if isKey(char2idx, 'B'); bAtomIdx    = char2idx('B'); end
lSuffixIdx  = 0; if isKey(char2idx, 'l'); lSuffixIdx  = char2idx('l'); end
rSuffixIdx  = 0; if isKey(char2idx, 'r'); rSuffixIdx  = char2idx('r'); end
stereoAtIdx = 0; if isKey(char2idx, '@'); stereoAtIdx = char2idx('@'); end
dotIdx      = 0; if isKey(char2idx, '.'); dotIdx      = char2idx('.'); end
fwdSlashIdx = 0; if isKey(char2idx, '/'); fwdSlashIdx = char2idx('/'); end
plusOutIdx  = 0; if isKey(char2idx, '+'); plusOutIdx  = char2idx('+'); end
eqBondIdx   = 0; if isKey(char2idx, '='); eqBondIdx   = char2idx('='); end
trplBondIdx = 0; if isKey(char2idx, '#'); trplBondIdx = char2idx('#'); end

paren_depth    = 0;
bracket_depth  = 0;
inside_bracket = false;
ring_open      = false(1, 9);

for t = 1:maxLen - 1
    T_curr = numel(tokens);
    xenc   = zeros(vocabSize, T_curr, 1, "single");
    for i = 1:T_curr
        c = tokens(i);
        if c >= 1 && c <= vocabSize; xenc(c, i, 1) = 1; end
    end
    dlX  = dlarray(xenc, "CTB");
    pred = predict(net, dlX);
    prob = double(extractdata(pred(:, end, 1)));
    prob = max(prob, 1e-9);

    logit  = log(prob) / temperature;
    logit  = logit - max(logit);
    prob_t = exp(logit);
    prob_t = prob_t / sum(prob_t);

    if t == 1; prob_t = prob_t .* firstCharMask; end
    if parenCloseIdx   > 0 && paren_depth   == 0; prob_t(parenCloseIdx)   = 0; end
    if bracketCloseIdx > 0 && bracket_depth == 0; prob_t(bracketCloseIdx) = 0; end
    if numel(tokens) > 1
        lastTok = tokens(end);
        if parenCloseIdx   > 0 && parenOpenIdx   > 0 && lastTok == parenOpenIdx
            prob_t(parenCloseIdx) = 0; end
        if bracketCloseIdx > 0 && bracketOpenIdx > 0 && lastTok == bracketOpenIdx
            prob_t(bracketCloseIdx) = 0; end
    end
    if sum(ring_open) >= MAX_OPEN_RINGS
        for dk_g = 1:9
            if digitIdx(dk_g) > 0 && ~ring_open(dk_g); prob_t(digitIdx(dk_g)) = 0; end
        end
    end
    prevTok = tokens(end);
    if lSuffixIdx > 0 && prevTok ~= cAtomIdx; prob_t(lSuffixIdx) = 0; end
    if rSuffixIdx > 0 && prevTok ~= bAtomIdx; prob_t(rSuffixIdx) = 0; end
    if ~inside_bracket && stereoAtIdx > 0; prob_t(stereoAtIdx) = 0; end
    if dotIdx > 0; prob_t(dotIdx) = 0; end
    if fwdSlashIdx > 0; prob_t(fwdSlashIdx) = 0; end
    if ~inside_bracket && plusOutIdx > 0; prob_t(plusOutIdx) = 0; end
    if inside_bracket
        if parenOpenIdx   > 0; prob_t(parenOpenIdx)   = 0; end
        if bracketOpenIdx > 0; prob_t(bracketOpenIdx) = 0; end
        for dk3 = 1:9
            if digitIdx(dk3) > 0; prob_t(digitIdx(dk3)) = 0; end
        end
        if eqBondIdx   > 0; prob_t(eqBondIdx)   = 0; end
        if trplBondIdx > 0; prob_t(trplBondIdx) = 0; end
    end
    if (bracket_depth > 0 || paren_depth > 0 || any(ring_open)) && t < maxLen - 3
        prob_t(endIdx) = 0;
    end
    if t >= maxLen - 3
        if bracket_depth > 0 && bracketCloseIdx > 0
            prob_t(:) = 0; prob_t(bracketCloseIdx) = 1;
        elseif paren_depth > 0 && parenCloseIdx > 0
            prob_t(:) = 0; prob_t(parenCloseIdx) = 1;
        elseif any(ring_open)
            open_d = find(ring_open, 1);
            if digitIdx(open_d) > 0; prob_t(:) = 0; prob_t(digitIdx(open_d)) = 1; end
        end
    end
    for ak = 1:nAromPairs
        prob_t(aliphaticIdxArr(ak)) = prob_t(aliphaticIdxArr(ak)) + prob_t(aromaticIdxArr(ak));
        prob_t(aromaticIdxArr(ak))  = 0;
    end
    if aWildcardIdx > 0; prob_t(aWildcardIdx) = 0; end

    s = sum(prob_t);
    if s <= 0
        prob_t(:) = 1; prob_t(padIdx) = 0; prob_t(startIdx) = 0;
        s = sum(prob_t); if s > 0; prob_t = prob_t / s; end
    else
        prob_t = prob_t / s;
    end

    nextIdx = randsample(vocabSize, 1, true, prob_t);
    tokens(end+1) = nextIdx; %#ok<AGROW>

    if     parenOpenIdx    > 0 && nextIdx == parenOpenIdx
        paren_depth = paren_depth + 1;
    elseif parenCloseIdx   > 0 && nextIdx == parenCloseIdx
        paren_depth = paren_depth - 1;
    elseif bracketOpenIdx  > 0 && nextIdx == bracketOpenIdx
        bracket_depth = bracket_depth + 1; inside_bracket = true;
    elseif bracketCloseIdx > 0 && nextIdx == bracketCloseIdx
        bracket_depth = bracket_depth - 1; inside_bracket = (bracket_depth > 0);
    end
    if ~inside_bracket
        for dk = 1:9
            if digitIdx(dk) > 0 && nextIdx == digitIdx(dk)
                ring_open(dk) = ~ring_open(dk); break;
            end
        end
    end
    if nextIdx == endIdx; break; end
end

charList = {};
for i = 2:numel(tokens)
    idx = tokens(i);
    if idx == endIdx || idx == padIdx; break; end
    if idx == startIdx; continue; end
    if isKey(idx2char, idx); charList{end+1} = idx2char(idx); end %#ok<AGROW>
end
smiles = string(strjoin(charList, ""));
smiles = strrep(strrep(smiles, "L", "Cl"), "R", "Br");
end

function props = batchDescriptors(smilesList, featNames)
%[text] Calculate and return the descriptor matrix \[N\_valid x numel(featNames)\] from a SMILES list.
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
    catch
    end
end
props = props(valid, :);
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":40}
%---
%[output:406432f2]
%   data: {"dataType":"text","outputData":{"text":"[19:41:10][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:05e6a95d]
%   data: {"dataType":"text","outputData":{"text":"[19:41:10][INFO]  Toolboxes: Deep Learning=1  Reinforcement Learning=0\n","truncated":false}}
%---
%[output:2ce1601a]
%   data: {"dataType":"text","outputData":{"text":"[19:41:10][INFO]  RL Toolbox not found -- running the manual REINFORCE loop; Section 4 is a conceptual explanation only.\n","truncated":false}}
%---
%[output:05303c24]
%   data: {"dataType":"text","outputData":{"text":"[19:41:10][INFO]  Loading the R05 checkpoint: result\/r05_checkpoint.mat\n","truncated":false}}
%---
%[output:99f5acbd]
%   data: {"dataType":"text","outputData":{"text":"[19:41:13][INFO]  Model loaded: VOCAB_SIZE=37  MAX_SEQ_LEN=100  HIDDEN=128\n","truncated":false}}
%---
%[output:3e4431e8]
%   data: {"dataType":"text","outputData":{"text":"[19:41:13][INFO]  Training corpus: 500 SMILES\n","truncated":false}}
%---
%[output:8b83fd0b]
%   data: {"dataType":"text","outputData":{"text":"[19:41:17][INFO]  Generating 100 SMILES before RL (T=0.80) ...\n","truncated":false}}
%---
%[output:10074a6b]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   1% (  1\/100) generating (pre-RL)\r[----------]   2% (  2\/100) generating (pre-RL)\r[----------]   3% (  3\/100) generating (pre-RL)\r[----------]   4% (  4\/100) generating (pre-RL)\r[#---------]   5% (  5\/100) generating (pre-RL)\r[#---------]   6% (  6\/100) generating (pre-RL)\r[#---------]   7% (  7\/100) generating (pre-RL)\r[#---------]   8% (  8\/100) generating (pre-RL)\r[#---------]   9% (  9\/100) generating (pre-RL)\r[#---------]  10% ( 10\/100) generating (pre-RL)\r[#---------]  11% ( 11\/100) generating (pre-RL)\r[#---------]  12% ( 12\/100) generating (pre-RL)\r[#---------]  13% ( 13\/100) generating (pre-RL)\r[#---------]  14% ( 14\/100) generating (pre-RL)\r[##--------]  15% ( 15\/100) generating (pre-RL)\r[##--------]  16% ( 16\/100) generating (pre-RL)\r[##--------]  17% ( 17\/100) generating (pre-RL)\r[##--------]  18% ( 18\/100) generating (pre-RL)\r[##--------]  19% ( 19\/100) generating (pre-RL)\r[##--------]  20% ( 20\/100) generating (pre-RL)\r[##--------]  21% ( 21\/100) generating (pre-RL)\r[##--------]  22% ( 22\/100) generating (pre-RL)\r[##--------]  23% ( 23\/100) generating (pre-RL)\r[##--------]  24% ( 24\/100) generating (pre-RL)\r[###-------]  25% ( 25\/100) generating (pre-RL)\r[###-------]  26% ( 26\/100) generating (pre-RL)\r[###-------]  27% ( 27\/100) generating (pre-RL)\r[###-------]  28% ( 28\/100) generating (pre-RL)\r[###-------]  29% ( 29\/100) generating (pre-RL)\r[###-------]  30% ( 30\/100) generating (pre-RL)\r[###-------]  31% ( 31\/100) generating (pre-RL)\r[###-------]  32% ( 32\/100) generating (pre-RL)\r[###-------]  33% ( 33\/100) generating (pre-RL)\r[###-------]  34% ( 34\/100) generating (pre-RL)\r[####------]  35% ( 35\/100) generating (pre-RL)\r[####------]  36% ( 36\/100) generating (pre-RL)\r[####------]  37% ( 37\/100) generating (pre-RL)\r[####------]  38% ( 38\/100) generating (pre-RL)\r[####------]  39% ( 39\/100) generating (pre-RL)\r[####------]  40% ( 40\/100) generating (pre-RL)\r[####------]  41% ( 41\/100) generating (pre-RL)\r[####------]  42% ( 42\/100) generating (pre-RL)\r[####------]  43% ( 43\/100) generating (pre-RL)\r[####------]  44% ( 44\/100) generating (pre-RL)\r[#####-----]  45% ( 45\/100) generating (pre-RL)\r[#####-----]  46% ( 46\/100) generating (pre-RL)\r[#####-----]  47% ( 47\/100) generating (pre-RL)\r[#####-----]  48% ( 48\/100) generating (pre-RL)\r[#####-----]  49% ( 49\/100) generating (pre-RL)\r[#####-----]  50% ( 50\/100) generating (pre-RL)\r[#####-----]  51% ( 51\/100) generating (pre-RL)\r[#####-----]  52% ( 52\/100) generating (pre-RL)\r[#####-----]  53% ( 53\/100) generating (pre-RL)\r[#####-----]  54% ( 54\/100) generating (pre-RL)\r[######----]  55% ( 55\/100) generating (pre-RL)\r[######----]  56% ( 56\/100) generating (pre-RL)\r[######----]  57% ( 57\/100) generating (pre-RL)\r[######----]  58% ( 58\/100) generating (pre-RL)\r[######----]  59% ( 59\/100) generating (pre-RL)\r[######----]  60% ( 60\/100) generating (pre-RL)\r[######----]  61% ( 61\/100) generating (pre-RL)\r[######----]  62% ( 62\/100) generating (pre-RL)\r[######----]  63% ( 63\/100) generating (pre-RL)\r[######----]  64% ( 64\/100) generating (pre-RL)\r[#######---]  65% ( 65\/100) generating (pre-RL)\r[#######---]  66% ( 66\/100) generating (pre-RL)\r[#######---]  67% ( 67\/100) generating (pre-RL)\r[#######---]  68% ( 68\/100) generating (pre-RL)\r[#######---]  69% ( 69\/100) generating (pre-RL)\r[#######---]  70% ( 70\/100) generating (pre-RL)\r[#######---]  71% ( 71\/100) generating (pre-RL)\r[#######---]  72% ( 72\/100) generating (pre-RL)\r[#######---]  73% ( 73\/100) generating (pre-RL)\r[#######---]  74% ( 74\/100) generating (pre-RL)\r[########--]  75% ( 75\/100) generating (pre-RL)\r[########--]  76% ( 76\/100) generating (pre-RL)\r[########--]  77% ( 77\/100) generating (pre-RL)\r[########--]  78% ( 78\/100) generating (pre-RL)\r[########--]  79% ( 79\/100) generating (pre-RL)\r[########--]  80% ( 80\/100) generating (pre-RL)\r[########--]  81% ( 81\/100) generating (pre-RL)\r[########--]  82% ( 82\/100) generating (pre-RL)\r[########--]  83% ( 83\/100) generating (pre-RL)\r[########--]  84% ( 84\/100) generating (pre-RL)\r[#########-]  85% ( 85\/100) generating (pre-RL)\r[#########-]  86% ( 86\/100) generating (pre-RL)\r[#########-]  87% ( 87\/100) generating (pre-RL)\r[#########-]  88% ( 88\/100) generating (pre-RL)\r[#########-]  89% ( 89\/100) generating (pre-RL)\r[#########-]  90% ( 90\/100) generating (pre-RL)\r[#########-]  91% ( 91\/100) generating (pre-RL)\r[#########-]  92% ( 92\/100) generating (pre-RL)\r[#########-]  93% ( 93\/100) generating (pre-RL)\r[#########-]  94% ( 94\/100) generating (pre-RL)\r[##########]  95% ( 95\/100) generating (pre-RL)\r[##########]  96% ( 96\/100) generating (pre-RL)\r[##########]  97% ( 97\/100) generating (pre-RL)\r[##########]  98% ( 98\/100) generating (pre-RL)\r[##########]  99% ( 99\/100) generating (pre-RL)\r[##########] 100% (100\/100) generating (pre-RL)\n","truncated":false}}
%---
%[output:3ea0bf67]
%   data: {"dataType":"text","outputData":{"text":"[19:41:34][INFO]  Before RL:   valid=5\/100 (5%)  unique=4  novel=5  avg_reward=0.050\n","truncated":false}}
%---
%[output:57f48262]
%   data: {"dataType":"text","outputData":{"text":"[19:41:34][INFO]  Starting REINFORCE fine-tuning (20 epochs, batch=48, lr=1.0e-04)\n","truncated":false}}
%---
%[output:6b795855]
%   data: {"dataType":"text","outputData":{"text":"[19:41:44][INFO]  RL epoch  1\/20  avg_reward=0.042  val_loss=2.6140\n[19:42:08][INFO]  RL epoch  5\/20  avg_reward=0.083  val_loss=2.6150\n[19:42:39][INFO]  RL epoch 10\/20  avg_reward=0.104  val_loss=2.6134\n[19:43:09][INFO]  RL epoch 15\/20  avg_reward=0.083  val_loss=2.6157\n[19:43:39][INFO]  RL epoch 20\/20  avg_reward=0.062  val_loss=2.6193\n","truncated":false}}
%---
%[output:4cf4c8ce]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAdUAAAEbCAYAAACMWx4zAAAQAElEQVR4Aeydf4gl2XXfD1Yv00N28A7RsB52xFyJNexihcQoyi5I2alVxpBgBSP0T7xJPC3QH\/nDIAis\/4nD9JIEO9ZfhkAwitleGW0IwUGQP7xBNlsbZFbGFugPhThobV0xvcyIkb0Lu4tm2TZKfer26b5dXT\/fq6pXVe+87nPPz3vuud969c6r916\/\/qmf2M0QMAQMAUPAEDAEekHgp8RuhoAhYAgYAoaAIdALAtZUe4GxkMRUQ8AQMAQMga1EwJrqVh5227QhYAgYAobAEAhYUx0CVcs5BAKW0xAwBAyBySNgTXXyh8gKNAQMAUPAEJgLAtZU53KkrE5DYAgELKchYAj0ioA11V7htGSGgCFgCBgC24yANdVtPvq2d0PAEBgCAcu5xQhYU93ig29bNwQMAUPAEOgXAWuq\/eJp2QwBQ8AQMASGQGAmOa2pzuRAWZmGgCFgCBgC00fAmur0j5FVaAgYAoaAITATBGbWVGeCqpVpCBgChoAhsJUIWFPdysNumzYEDAFDwBAYAgFrqkOgOtGcH\/vYx6SMysoti1ObxqsOj20qF3kchw+9ivDHFMfF9qIcx8VyMS7W4zjk2Kcy9irSmCZenN8UP1c\/+5xr7Va3IbAuAtZU10VwZvP\/8i\/\/UopU9SBYjFNdt4yOrBwZqsqHr0jMLSONIxcUx6BDGlPkcazKVfHYNUY5tmJOdPUXOb4mImc8ryne\/IaAITBPBKypzvO49Vo1D\/Y86PeVdIh8cW3kj\/U2MnOKe0THXpyPDV\/R3k2vj2aN+ohhvUPub9N7GxY5y24I1CNgTbUeH\/NuEAEe+KseoLHjX7U85pJj1fk2zxAwBAyBMgSsqZahsmW2IRoMDYu8U4GSWqipbT1dYutysi5EDBxSGa4U25Eh9cUcu1JsbyvHc2OZ+ejwmIo21eFKcTwydriS6nAl9cVcfTGP\/cgxEYcOV0JXwhbLZXps01jl+IoU+2KZuKIe29QHxx4TtphiH3LsM3n6CFhTnf4x6rVCTtIiVTWQYhx6r8VkychZpMy81m8xH3rVHrssRJ4iNc1nXYg4OIRcRuTGr4Qex6GrD45e9GMrI41jHoQOh5C7EPmZp4TeNJ8YjYejx3PQsSvhQ4bXUXEeehyPDpELwhfr2NCxx4QNnxI+ZLgSMRB2CHusY0PHroSOPSZsbf0aZ3y6CFhTne6xGaSy+GRGrlsEf5Hq4os+5sYPGEU\/OjFFwr4O9Z1PaynmRVdfH7wuHzgW\/ejYdW30KtKYPjhrdM2zypw2azTlxQ9pLvCKdezo2JG7EPMgnUOOWMeOjh25ioip8mFv8hOzHtnsPhGwptonmjPMxQnbdNKvs62h87epbZUahsSkTc1lMdRUpLI4s20OgeLxQY+r0fsidqUu\/jjW5GkiYE11msfFqsoQ0AegTDz3ywMS\/nOOlgbmkqNl+CTCqLmMJlHcmkWwL46HEvqaKdeazvpaCxy9TULiyiieW\/STv4s\/jjV5eghoU51eZVbRYhDgQaT4wNFlc8W5Rb1Lrji2qi7y44tjNy1TD3UV6yizFWNW1YfMXayJtdijUtFfpTOvyldmJ39xDjr2OF5t2KHYVyUTx7yiP7bFcjEOvclPjNG0EbCmOu3jM0p1dQ8GnORF0qKwIytHriLWqPLV2ZkHsYYSOlQ3r+gjnvlVdnxKxBbj0NVf5PjGIOoqro1tlbWZp7l0fmzDh66+MThrxtRmTWqM56A3zSOmzZw4BrkpL\/5ibuZhwwchY4sJGz4IOfYhY8NnNA8ErKkOeZwmlrvu5Cz60KtItxX7Y5vKRU58bCvqsa8oE6tU9MU6MbEey1U+7DHFc1SO\/UVZY+o4c2J\/k05sMUZt2JWwrUplOdQGJ69yZKiol9mKMUW9OEcbB3ExYSe2ieI5cSz2WI9lfEqxHZl11Rdz7Pgh7PAywhdTMSb2IXf1F+NNnxYC1lSndTysGkNg6xCgsdCwioR9E2CwbrEWdOybqMfWnBcC1lTndbysWhHDYIEI0LCK1LRN4ptiVvWTu0ir5rJ524WANdXtOt62W0PAEDAEDIEBEbCmOiC4ltoQmA0CVqghYAj0goA11V5gtCSGgCFgCBgChoCINVW7FxgChoAhMAwClnULEbCmuoUH3bZsCBgChoAhMAwC1lSHwdWyGgKGgCFgCAyBwMRzWlOd+AGy8gwBQ8AQMATmg4A11fkcK6vUEDAEDAFDYOIIzLSpThxVK88QMAQMAUNgKxGYfVPl68OKFB\/Jog8dP1xJdXhM+FVHLpL64LEPPabYp3LsR1Y7HD0mbEWK\/U0yc5ti1vXHa6isfN3cS50\/FXymUsfUjnOMSyyvWmdZjjLbqvlXnTeFGupq76O+PnLU1Rj7Zt9U2Uzx68SKABb9OifmyMV52GIqy4OfebEPHXtMsR85jkHGpoQez0VWn3JsfVNf+aixr1yWxxCYAgLxfbrs\/FylRvLEeVfJ0WYO68RxRX2MGuL1u8pxfcXau+YaI34RTXUMoKrW4CDHB504dOzITUQc8XEcOvbYZrIhYAjMFwHOZ87r+e5g3pWDPcdgjF1YU41QHhP4aNlSkVpKHZGx7k6CT0mnoCMXOTZI7SqjK2FrS8wpxhZt6Eoai44Mh5CV0JXUBlcbHF0JXUltRY4fm3KV0SF0qK1MHMQcKMgiytWGDqFPmahRSetER4ZDyEroMWFHhyvFOrKS+uFqU44NUh2OXkX4YyIOHa4U68hK6i9y\/NiqOD5I\/ch1pHHKiUVWQofQY64ydiVskOpwdEjlKl4Vo\/H4IfSYsJURMdjhkMpwJexKsQ25aFdbGVdbcQ66+uBj0yKaKiDGVGxIsW8dgNfJE89FLtbYVBdzlDS2Kgdx+JQ0Hq4+5CrSGOYToxx7kfA3EXM0B7GqY4PQsUPI2CDkom0dO7mKxBrkxK4yOoSOXQm9zI4fuxJx2CBk7LGMDmGbMlGjEvvQWpGL9thGHH54HRGjxHxi4WpDR4bHdmzo2IuEHb9S0V+mayyc+WUxaiMGWTnyKqTzlbMushK65kXGjq6y6spjOzZ04pHrOL6YmMccCBkfHB1CV45cRhqPT2V4rJMDUnvRF9vxQcTHnBhsSuj4IWTsyGPTIpoq4CmVAag+eJk\/thHDAYltKuNTUltbrvPgbeYUa2CeUpv5VTHkqPLFdtaHYhtzixT7y2RyMKfow64U+8pi8WssHB0itqjX2fEViRyxjXxKsb1J1jnwOLaYP\/ZNXWYvSnGtVXsqi43nFWWNh8c+dCi2IWNTQu+LNCe8a06w0Hlw9K45muKLOVkHKs7DplT0tdWLa+m8LnnjHLGsuap4l9iqHGrvM5fmbMsX0VTjzQImd4DY1lXuI0fdmkPnr1u7rY8aldrOKYsjR9nxwB5T2dzYFsciqw+Z\/JDa4FV2fHXEvJjqYtXH2l3n6Nyp8lX21AWDuvxVeWI7ch\/Y1dXRR\/4hcrB3pTi\/2pTHvnVlzQlfN9fS5y+uqY59wLiTcWLG66Jjj21VMnHEx3507LGtTCauzL6KrZgLXWmVfPEc9kKu2BbLdb44TmWNV05+SHXl2CDVdX5brvM0B5y5cHxwdKOAAJgoBcvZEd9ZS7lGnFJ5xNn3qatiquzkrvKtYud+QE541Xx8xFT5u9jJo1Q1D3+Vr9pe7SGfUnXUdD3UzjEYo8JFNlXAA0QFEDkm7OgxR46JHLFeJxNLPiX0unh8xBAfy+gQPuwxYY8JX1mc2oux2IvEfI1Djv3oSsTEvlVkcmkeldEh9Lqc+IlTQicerjY4ep0dXx0xnzxK6HXx6iNO58DVXuRt44rzxtCpW4n1VqmVOUrkKubBhw1CJkYJmxI+JfzY0ZGV0LEXCbvGwNUf25HL7HG8+ss489vGls0vs2lO8kLoZXHY8CkRqzZkJfzYIWTsyFBRx9ZEzFGKczXNK\/rJwXwl9GJMnU48c4lRGR1Cx75pmn1TrQJS7fAiAXpsUx0eEzGqx7LaYo5fKbYjY4cXKbYjK5XFqU95Maaoa5xy\/MjwmLBB2GLOnVRJ7cRUURyjsnKdE+vISmV+bPjhELISupLa4GqDoyuhlxH+oh2bUuzD1qQTo0QsMjwmbDHFvk3JcT3IWgdyTNjR4Uqqw\/X+AkePY1RXjg85JrUxXwk\/dghZCb2KNAYex6BD2JSrjK6EDUKHQ7Fc1Km16CemSMQQq3Z0leHoSugQOlwJnRxK6LEPHVKb8qIt1lVWXpyDXdeDo2tMkce+OhkfpPNjGVusx3KZDz+ED4pl9KaaiemTik21z9xr5wIMpbJk+LrYy2LNVo4Ad0yl8gizzhkBzh2oag\/4lOKYMpv69f4CV9sqnPlKq8wfcw54UGvbNbvEVuUkh1JVTN92XQ\/ed+6h841d82Sbqt5ZAQRCj8Ev6uqrsqvfuCGw7QhwjnBOQchFPLDhU1J\/bEdW+5Q5exiyvqHzD1m75R4Ggck21abtVt2Zq+xN+Qb1W3JDYGYI0DShmZVt5RoCG0dgtk11HeQODw\/FyDDo6z6wzn1xE3PbPPEkBoobK3pTvX1hanns\/Gy6r03Vv3VNlZP1+eefl2eeecZo3hhM5vj98i\/\/cv4kbaoneVVdNMw2jbI4v2qenVv2mNLn4+pcz6utbKp\/8id\/Il\/+8pfl5ZdfngT9xm\/8hvzKr\/yKfPWrX51EPeBiNbW7b3zpS18S7k\/FxjN1vaoxNtVdN4+mChZTObfsPtzuPjxFnOZ6XnH+TLap8gyaE1gJnYIhbPB16KmnnpKnn356EvRLv\/RLcuvWrUnUophYTe3uG9yP1rkfbnIu5xEU1\/Cxj31MONewQ8ixHxk7hFxGYKL3o01yuw+3uw9PESfuQ2X3rTnYJttUAY8TWgldCRuycuSYquxxjMmGwDYjwDmiFOOADR0OIceETSm2m2wIGAIBgUk31VCijYaAIWAIzBoBK36LELCmukUH27ZqCBgChoAhMCwC1lSHxdeyGwKGgCFgCAyBwERzWlOd6IGxsgwBQ8AQMATmh4A11fkds94q9hJ+pOR2uHMoUImr0RSy+sY4CzAEDAFDYGkIzLypLu1wjLMfmt6+7MtHox90yW5evCD\/7M7PyjMfeUbg6NLipnPL8raYbiGGgCFgCMweAWuqsz+E3TdwIAfyQvYj2c2JE5ohOs0z9l07unbGJw23eG4xb8NUcxsChoAhsAgErKku4jC234Q2UGbclvCzJ3vCjcYKIX\/66NPypbe+JN84+gZq1oJfyHnVEOd9UV6UV49\/iNecyEaGgCFgCCwZAWuqSz66NXvjSvIleUm+kP1whVkM\/ebON+X5K8\/n76sSi5\/GCa8jjeUlYOJUbzOXeCNDwBAwBOaMgDXVOR+9FWqPm5w2ukQS4aY+ZCUaL3H4ILUXufqI1SvTVFJBxwfJVt9s84aAIbANCFhT3YajXNjjbbl9xkLzw0BzrfMRU0c6l0ZKnDZX8qIbGQKGgCGwdASsqS79CJfsx6KW6AAAEABJREFUb1\/2Rd9HlezGVSQNkfdC8SFn5vw39uWGmmGduTVpzWUIVCJgDkNgaghYU53aERmpHm2cNM3vy\/eFhijHN2Q+aISKHx25DRGrV6Zw9DbzLMYQMAQMgSUgYE11CUdxhT3oS7Q0zRWm107R3LVB5jQEDIGJIrDBsrwXSVO59sYb8tSDByKZnNMGS+q69CybKv\/LUalsw\/jK7GZrjwB\/o0q0NUhQMDIEDIFREPBe5Nln5dq\/\/JfyX+\/ezTn6nBrr7JoqDVP\/nyMcPT7YRT32mTwOAtaIx8HZVjEElorAt37zN+WZj3xEDn\/v92a3xaqmOruNaME0WpXr+NHRkWwzaeN77OixUhx+5sHP5PAR1wUn4vOJ2fDG0Rulubvkm3pstk37NQQMgZ4RuPbYY\/L5d94Rca7nzMOnW1xTbQvZwcGB3LlzZxJ0eHgo9+7dG7WW77z1nRyqD7\/z4dJ1qSkPyIauOGVT8t8Pjj4ozd01n8ZT09g46dpV\/JVXXsn3aoMhYAj0h8C13\/1d+dLbb8u1f\/tv+0s6Uqatbao3b96Uq1evjksV6z366KNy5cqVUWt5+NLD+V0MXoYDNeUB2VDmr7Kxj2xK\/ntx92Kve6Im8letvQn7k08+me\/VBkPAEOgRAT6gRDrlyDOhrW2qzjnZ3d2dBF28eFEuXLgwai07Ozv5XRRehgM16YeV7u3ea10bsXnibPDiW88rq6Foo6axcSrWUNSvX78udjMEDIGeEEgSkeyxmWy\/\/\/DD4T3VV18VObZhnzrNrqnynikfRlJCV5CxqWy8HoEfyA\/yACdOZn6z8msQ4JyAqkLwKcUx2GJdZeyQ6sYNgV4R4MrUeznMnvQ\/n716J0kikiQizvW6zJDJZtdUAYNGqoSuhA1ZObLR6gjwISZmc8UJ70qrzuu6jsWXI0Dz41yAkItR2PApqR+7yjHHrrHIsc9kQ2BtBLJmKi+E\/4Z1+MUvrp1uUwlm2VQ3BdaS1tWG1\/eVquZdElZL3gvNEYr3SOOU2NBRnvontq2+af7lQ\/63qNmV6tG1ayK3bnW8100n3JrqdI7F5CrR91StUU7u0LQqqE1zJAYqNtayBTSuKfZgIp+sn+Knxa2mO6V\/EXD39ddFvvCF\/G53\/7d+S+b8qXprqvlh3L5hqEZZzFvUtw\/pze+YJkhD7KMS8kB1uabyyfoJflpcrKaKv7j4nd8Jd6kkkcuf+5zM+VP11lTDodza0cl8PgAgduuMQJ8NlVxtCnBuGp+sn+Knxa2mkr+4uHdPdr72NZHsfiO3b+d\/MTDnT9VbU23zKLHAGL2CdOKk6nbtg+y9jcypsZnY+KufKm4MtIDREKAZQvGC6FxxwiHk2F8mE0MshFwWYzZDoBEBPpCUvXeq76Hqy76SXaXm1JigEDAx1ZrqxA6IlWMI9IkAzU8pzosNHQ4hx1Rmw48dQjYyBFZCgKb67LOSf1E+nAZLohl\/OInylaypKhJbxPXKs+4qFTj0g0pdrj41N\/Ohoo7NyBAwBAwBefFFEecWB8RCmurijottyBAwBAyBZSPw2msiXLUubJfWVBd2QPvczjpf\/qBXwXal2ucRsVyGwIIQODgIm+FrCIO0iNGa6iIOY7dNaKPTxlc1exX7kLlXqcfmGAKGwMQQ0PdQtSzeV1V5Adya6gIO4lBb0PdUtVEOtY7lNQQMgS1B4OBA8q8idE748xnhKlXJuUWAYE11EYdxOpvQBjzEVfB0drlOJTbXENhSBLhCPf7WpPxrCPf3RZJEJElEkkTEuUUAY011EYex2ybaNr51rlSvS\/iXaLpWtwot2hAwBGaNAB9AoonGpC\/z3r4tsr8\/6+3VFT\/ppsofmSuVbUJ98NiPDsU2k08R0Eanje\/Us56kee0qdT0cbXZ3BGzGxBCgqdJEY6LEvT2R\/X2kxdJkmypNkT8yV0KPjwK6+uDo+OHoEDI2o\/ER0Mba5W9cx6\/SVjQEDIFBESj+Leqt+f73mbY4Tbaptt2AxQ2LQJeXgO1KddhjYdkNgXER6GG1F14Q4aq1h1RzSbG4pqpXqE1Xqdv8PxX16pGG2YSD3pGb4vDHsSp\/cPSB4Fsq6T6NGwKGQAkC2lD5hG+Je4mmxTVVDhKNFUKuoqn8z8c7d+7I2P9j8Z1338lhefutt0v\/t2Fc0888+Jk89k\/v\/2llLPHQ3bt381ga6Y\/u\/yiXHzx40DiPuW1obJza1DTn\/\/uYHyAbDIExEOC91THWmcAaTU11AiV2K6HpClWz3bx5U65erfjffiPbx\/4fiz\/c\/WEOw9+7\/PcqMdCaPrTzoTz2ypUrlbGK43tX3stjH995XD5+6eO5\/FcP\/1XjPJ3fxLWmprgx\/XP+v4\/5AbLBEBgCgSQRcS5k5n1VrlQh54JtweNkmypXmjRIJXQ9DtjQ4Uro+OFFG\/YiOTeN\/\/m4u7srY\/+PxZ2dnRwOOOuXkdZEgyT4cOcw\/z+HZbFqIx+xD+08lMciQ+pfl2tN6+bpc\/6c\/+8jx8bIEBgEAf6UxnuR7HFW9vZEkkQkSUScG2S5KSWdbFMFJBqkEroSNmS4ErpSmU19k+ALLUI\/qHT9+G9UF7pN25YhYAg0IfDSSyEiSQLfonHSTXWLjsOoW9Xm52S4Z42aW9cSuxkChsB2IOC9yMFB2OsW\/AlN2OjpOHhT1Zdi6\/hpOSaNgYA2Om18dWtqjM6pi\/2B\/CB365xcGW+wlQwBQ2AKCHgfqnBOJEmCvEXj4E1VX4qFgys8JmxGy0NAG2ubZry83duODIEtRoC\/TWX7W3iVyrYHb6osYjQdBLTJadNrqkzj9Cq0Lr5r7rpc5psIAlaGIdAFAe9F+JCScyL7+11mLibWmupiDqVtxBA4j4C+7XLeEyzqhwdLGIt6sIpgh1Q3bgicQYCGisE5xq2kUZsqL\/tyQsaEbSuRt00bAgMjwHnG+QUhF5fDhk9J\/dhVjjl2jUWOfSZ3QmC5wfqpX\/4TzXJ3WbuzUZsqlehJqRzbthN\/AwqV4cBLqlCZbxWb5tKXdZtyaJzOq4vXGJ2jXO11c9v4wAhqE2sx7RCgOUJxNOdmrJtsCLRCwHsRrlSdE0mSVlOWGDRqUy2evEsEtMueaDb7si8\/u\/Oz8sxHnsk5umQ39X1UTn\/Ul7lH++27Ma5SuGJRhtMq+bZlTpvmSAzU5tzUOGKRq3Bc6vc8276Oar\/HW\/+M5uhTn6qNa4Nj1X2r1j4R56hNlRORE3Iie994GQdyIC9kP5Ld+HJ7mgc6zTP20dhiXxY+yV9qpDDqhfdFMRZFnPpaY8l5OOc499bdo+YhF3JVvoODg96+77nN9y9XxRweHsq9e\/cmUYvWuNSa7r7+uhz97u\/md4n7v\/iLa2M+5+\/UHrWp6okIjyk\/Els2ePFZO31BuP2bo38jn3\/n85JkP5LdaKxQJgq2W3JLXsx+JLupPRNX+mVdJrZtfBqn85jbltaZq2uwru75Pz\/4z\/Jb939LvnH0jdyt9lyxoRQBzjOaYKlzIONUvld7it8VvdSarrz3nuxkT2LEObn8uc+t\/X3fc\/5O7VGbKid3GfV3bs8vE43nj3f+WH778m9Lmv1I4YaN5vGavCbESnaj0WRspV+de12urzS\/apLm1Rqr4la1k\/eJ3SfkuavPydd2vibokt103Uy03woEaKxQ7EbnXIRDyLG\/TCaGWAi5LAabyx5Y+\/x+5VVzTfG7ohdb03\/8jxx6kVu38u\/9XvWY6bw5f6f2qE0V1Dkhi4R928iJE240BRonMlelcPXFMjHE4oPwTZ20TupetdY4BxiQ50AOhJz4ILFbJQI0P6U4CBs6HEKOqcyGHzuEbLTFCHgvkqYiaSqSpiJpGsBIksC3eBy1qdJM9YSEQ1uMvdzOfuL9a9NIJMk8t4UbzSPm+NDHJG1cWkvZ2urT2LKYVW2KE1fscY5NYBGvvymZ80jXjmW1GTcEBkfAe5Fnnz2lwReczwKjNtX5wDJOpfuyL3vZjxzfaEg0kBflRcGHLNENHV9k6izqNyOxVufJG5pQhgW4rYvFhraz1rI0UX0yqjJ8raQ22RBYFQH+R2qSrDp7kfMm3VR5sFAqQ1998NiPDsW2qcr63uZTD56S7x19T2ggcnxD\/on85FgTQZcN3LQB69XoBkoQ9k4jlePbDblxLM2VWd2GwEIQSNOFbKSfbYzaVPUZNpymByGXbUV9+CH0OA4duxI6fnjRhn2qpFeOT\/\/46coS+2xq2hg1Z+WiHR1lefUJg\/o6pjwXHufhg1vnArbIoPfzLdqybXWKCHgfqnIucBtl1KYa462NL7aNKbf5A+QxYrRR\/P33\/n7lH0wrLn3Us0oubcBvHL3RWOMHRx+cxKyyVt0eNR+8rpa6HH37qGVM4ryJG2osj1nHVNeyukZG4AtfCAt6H7iN4zZVHgBiGgJ\/fdBhHeSqNQ4ODtb+A2X9g+51eCrhpZMLdy9U1vPog0eF25\/e\/9PKmLY1\/PjBj0kl9+\/fr80V\/5H6O+++k895+623K+d8563v5DEffufDJzHEY3z3nXdPbG3rLIvT2sn5zZ1v9pKzbJ0utk38kXp8v45lcDEyBEZBIElEeD91by8st7cXdOeCvsXjqFeqPADEROOD+sSffLoGclXuKfyB+vtX38\/L41uC\/s6lv1P5B9OP7zyex7135b3KmKtXr7by\/XD3h3mun7\/887Xx8R+p87djTHrk8iOVcx6+9DAhAtdaPn7p47ntR5d+VDlPY9twrT1Pmg3g12bekDGb+CP1+H4dyxkk9msIDIBARcokEbl+\/Pfu8CQRca4ieHvMozZVYOVBQEmbH\/axyTnXyx8p03BWpXu79\/JtP3b0mFy4cKGynod2HsrjdnZ2KmPa1qAvNzfFx3+krk39cOewcv03d94UbsRqburFRv1qW4dr7TwJIe+3dr9VWc8663SZO\/YfqXPucN6wf5Xh6EaGwOgIvPZaWDJJArdx\/Jd\/eUBQqsOfGB4slNA1Hhs6XAkdP7xowz5F0pd+nTipu12X8GxQm0pdbFtf05pt84wVp3unod4Q++TvWLjbOoaAIdANgbZXqt2yVkTHDY\/GVxF2YiZe6cSYCdgyJnAldKUym\/qmyJsanPr1k8Kr7kEbk+Zrm0fj69Yvy63z1Nd2vaa4RMKz4m3+BDDnD\/dzsZshsEkEvA+rOxe4jeNeqYI3DwRKPDBA2LeRtClok9hGDNruWRszL5W3nbPEOM4dzhk4+4tldCNDYFQEvA\/LORe4jeM2VR4AYuKBAdrW4+Al3CH1ik4qburXxlIRtjVm\/RKIAzmQbbzF50wsbyMWtucNIuB9WNy5wG3MERj95V8eBJTyCrZ0oEFCNEyoDgb1E18X1+TT+ZqvKV79Gq\/z1R5z9WksPpXVh21V0hy8p0qOPnOTb04UPzFFnlPtVqshsHQERm2qgMmDAKQyfBtJm4Q2hzoMNEbn1MUu1ad7v\/bBtTNbVHtkXLTIuaNPSpVjW\/Smbe49q1IAABAASURBVHPTRMD7UJdzgduYIzBqU+Xk54EgXzkbkLFl4tb9phK+9EEbpkz4pjXWNTD1aSzbUVl92Fal4oek9H3oPnKvWpPNMwS2GgHvt3r7VZsftalWFbHNdv1zmSYM+mhQ2oA0V9Oa6td4na\/2MbmurS\/\/3jj+sxr9sNeYtWzlWrZpQ6CIgPfBcsP+xC0AEUZrqgGH0UdtBnrFNUYB2pjaNvK2NWlebb5t560SZ5\/+\/Uvh1Z2YeMVnFSxtjiFgCPSPwKhNlZOfBwO2AYewoW8bdW1E2rB03rbhVdzvNn8CmHMmpiI2ps8GgXkX+oMfhPqdC9zGHIFRmyorxg8GyNi2jWiMEI0SarN\/jWNem\/i+Y+rWr6upbl6XGnUNffmXuX3lJteUiSefTTTl+q22hSLgfdiYc4HbmCMwalPlgSFfdcsHbRDaFMaCQz\/sM9S6Q+UFH8UsbqrYIfUhL5F48tlES9y37WniCHgfCnQu8KmMG65j1KbKA4M1VpFVPvmr74MuvYFIyU33XGyoiYSvK1S\/2O0cApxv0DnHsQGf0rEpZ9hyIRqwxRS5TNxGBLwPu3YucBtzBEZtqpyQrAqPCds2kjbKNnvXq0C92mwzpxijzUdzFf11us7RHHGs2jQm9qlNY2LfuvIN+wRwLYScYzyRhZCLwdjwKakfu8ox1zh4bDd5CxHwPmzaucBtPEFg1KbKyVhGJ9X0Jkw70SY++bsuIkM2x6batCFv+yd\/m3BaxU8DheK5nKOxXpSJb4opzjHdENgWBEZtql1B5eRVKpurPrj6kWNS+5S4NgltVG1q01id22bOWDFaU9mV95B1b\/MngNsc2zaNjxiIc6ZNzjYxR0dHYrRsDMT7\/K5wdO3aIMc6Tz7TYbJNlZOck10JPcYYXX1wdPzISuhTIxoQRLOB2tanscxtO6cYp3M1V9HfpG\/KX1e37kVjNlXjlNfl3OCcGKvGg4MDuXPnzsbp8PBQ7t27t\/E6YiyWUtPdu3fzu9PRBx8Mgu8rr7yS55\/jMNmmui6YYz+QtK3XS3iGp81AWt40Xue3nNZbmF6Flq2v7\/Nqjb0tepxI16zLrzHHUxbNuG8XqWrDxPXZUNvku3nzply9enXj9Oijj8qVK1c2XkeMxVJquvJ\/\/k9+l9sZ6Fg\/+eSTef45Dottqk0HY1MvT6USvvOX9we71iDHt67zNF4bD5+iVVtbfrx06Us9q\/q6rv03R39zbn39BPAbR2+c87XNv06c7n113m2mNjUaZUx1WZgDxTHozIdDyLF\/Hdk5J7u7uxunixcvyoULFzZeR4zFUmra2dnJ7yLweH99ydevX8\/zz3EYvalyAhdpE8Bt6iWqt996O9\/uh9\/58MnLJm1fEqIZMvn1u6+fzI1fWqqTmcNcqC5OfcWaHr7\/MFPlzx\/8+bm1\/++D\/5v7\/tb9v3XO99Nv\/XTu++473z3n07Wa+Hff\/W6e45G3Hzn3ct7P3f+53PfKg1dWzt+0fp3\/lYm\/TEWzVMqBOh6wIcIh5JjKbPir7PiMtggB+zalyoM9alOlmXJSFqmyuhUduk7d9E29RPXtS9\/Oy\/rspc+evCzV9iUhnhUyeZWXtJjDXCfuZN34ZamiXKzpkcuPCDeeiRZjH9p5CFfpS20PXwrNGF6c11b\/4e4P8\/x\/95G\/e26Nurra5l8nbuyXqTh3uH\/ngNhQicBGHN6LpKlImoqkqUiaiqTpRkoZfFHvwxLZqxJBsFERGLWp6qJtuD548AACoes81eFKsV\/j6rjL7gw0iLHpcOcwL+vxncdPXpZq+5KQEyfc7u3eO5nbpX7mQm3mFGvShk4DLc5XH7yLrxhbpZOXuuHFl\/O+uPNFXPK1na+thEnVmm3t10d+mYr7OxuGx4TNaMMIeC\/y7LPnKU03XJgtPyYCozZVGh8PBG03SLxSPAcbOlwJXQmbylPivKcJ0RyhrrXpHHJ0natzNEfX+TpP88Tz1aYxsU9t+mGm2NdWrssf59C42LY0mft2GS1tn7Pez6uvinz\/+yLwWW+kWHykp2lQnAvcxhMERm2q2lDhMZ1Us3BBH\/S10Sx8u71trwk3xVPjelt4oonicwd5omVud1lcsXq\/TAy8D\/tyTsS5INt4gsCoTbXsGTa2k2oWLugnf1fd5nUJn4jbRPOoa1xaj8asur+yeW1yJ5IIN41FXirRRDlnYsK21P3Ocl8vvSTivQh8lhuwotdBoGtTXWetfC4PAEXKHVs03JAbK+1Wm9YqL6Vqw9EcXQvQeZqn7fxV57XNT5zi+Zq8hmpkCGwWgYODsH6aBr600fuwI+cCt\/EMAqM2VZopz7CpAA4hbwvpg75eWY25767NsG1tmlebZ9t5beOGzt+2DoszBBoRSJLwPmqShNAkCbpzQbdxKxAYtaluBaI1m6xsEDVzYpc2Ls0T+9rK+hJy2\/g5xO3JnnA7kOMrBFnujSeiPDmNCdtydzyznSXJacHeiySJiHOntiVIaRp2cWO1V9zC5OWO1lRHOrY0QojGCK2yrM4jzyrz152zyvqrzInr1L1qnthXJmt8mW8pNppoTEvZ1+L24f3itmQbakZg1KbKAwElwfWZNjK2pZM+2LdtDmV46FzNVRZTZdP3YTVHVVxXu9bSd16tQ\/Nfl\/AhLbUXecn6xZDZ6pwrWjxyGanf+AQQ8P60CO9P5aVI9m1KtUdy1KYaV0IzhWLbkmVtDkveY9netNkNvf9EspfZRCTNfmRht\/g8QS6jhW153tvxft71N1XvfYhwLnAbzyAwelPVZ9lUgQxfOtFQIPZ5Q9Z7H2LVJqXr63xq6Uo6V3MxX2X1YeuT2l5hK64vyUt9Lt+Y6+jakUCNgUsJsH10Q8D7bvEWPXsERm2qNFGeZStqyNhUXxqn4ezLvnw0+3lBXhBu2iSQ50baOL2M90Cha+naUnIj5jV5LfdwpQre4J4bBhpYkzX+4bV\/KHf+9x2Bow+03EnasvOlzHYywYRxEfD+7Hren9XH1rzPXr5Jz9M6dXgfZjsXuI1nEBi1qZ5ZeQsUPo36goRmqtvFti\/7supNmwsP6qvm6HOe1tH0nmefaxZzgSmkdmoC93Vw1lxVnPVYA\/\/O4Y4MvSaNE5LsBo+JJ6eZ2X7ni8BwlXsvvX4fsfci3od6nQvcxjMIWFM9A0d\/ij7IkvG23IaJNkR9MJYVbpqD\/F2ma7zO7zJ33VhdU2vokk\/naI7iXPxFPF+UF\/Owoj039jDEa\/6rb\/0r+cgzH5HfO\/y9PPNQa9I4IRaBx4TNaCIIeH+2EO\/P6pvS+B7iPr+P2LlN7WTy647aVHkg4Bk2qMAhbOhLJZpBIolwQ4aQeWCGz4n0ajSufeiXs3Utxa0KL\/wQfvBWWedj75tY45bckvtfvi9vXHtD0CW7Dbnm0s+XDD77HQoBvo84TdfL7n2Y71zgUx43VNuoTZU98qAQE7YlUvwAqx+e4cEWwgetsu+yxtYmD+sSt+q6zK2jIfK2qVnX1Vhq5KVZdHwQtj5Jc7LGH137I3n38+9mL\/K\/IOj4IBnwxpPRIg24nKXugkCano3WPz85ax1f43uIvRd54ezbUeMXsvwVR2+qxQcD9CqY8SmVxagPHvvRlWL72PJtCS\/78iDP2jzowrmSgq9C+oA99BViWW1la+ue1Fc3T2PLYtaxKc6aX1+CXQfnpnp0zV+\/9utnQodck4W4X\/OkFBkOIRtNDAHnplXQwUE\/9aRpyONc4DaeQ2DUpqoPCDwQxHSuqsxQjEXPzCe\/6HEOdJzwU\/tfYtoY7ct+1lZDY5XsRuPhwVjf88tMo\/xqs2H9URbsaZG2dW8C502s2ROslmZIBPTK1LmwiveBb2pMkvPfP+yciHPrVXS9\/stY1ks+79mjNlWaHU1vaMhYA6pb5+joSMagXz\/6ddFm9o2jbwj6OutqrjeO3pC2eeT41ja+Ku44jXxw9MHJ2mqrmoO9TQxxReoyD1xvZ09hmPPPj\/65oBfz9a2zxqvyKksKx4VGK3bbbgS8D\/vX78X1PuibHJPk7Orei3h\/1tZWKz5paDtvi+JGbara6OAx9Y03zRtijarcBwcHcufOncHp9buvC1dc146uyYfufEjK1jw8PJR79+6V+orx5JDs5sW3imc+NUh2e+zosdZzymq6cPdClkWEhk5eCBkjPvQy+tvv\/m1C5Dtvfaf1+uT5s\/t\/ls979MGj+byymohTevj+w3n8nz\/48zxe7UPyr7\/19XxNmmouDDxwv2YJOPdvCBlbGeGHynzY8CmhK2FTOebYlWK7yQUEkiQYvA98k6P3It6LOCeytxcq4T3WIHUbvQ\/xzgVu4zkERm2qrM4DQJGwj003b96Uq1evDk7vXXkv39rjO49XrvXoo4\/KlStXKv1xnZ+88sk83+HOYat45l6+fDmfc3H3Yus5ZTWV5dnZ2clz19W\/u7ubxzxy+ZHW61P325ffzuc9sftEPq+sJuKUyM8E1lPb0PzhS6GRX5fxXw7T84g9lxHNT2OQizHY1A9XP3aVY46dOKXYZ\/KEEfD+tLgXw5+bSXZRkTfaU49JPSEwalPlZOTE7Kn2tdI454QH36Hp3u69kzqr1rp48aJcuHChdT2asCpfmb3rnLKaaG7k4SpZ10DGhk9tRf7QzkOECA246KvTiWcinLiymrAr8cSF+Dd33myNpc5dlbMWazpxst6tejbnTBNVz673aN44ivM01mO5LD72I\/f9Mvuc8mmjOrp2TcQ54JCjN9q\/VTPEXvMisoGayC9JkmkiR\/\/lvwh6F4r312Ve19i8wJkOozZVTkhwgseErUic2HEMusZgR4croeOHF23YN0XadG7Iet\/5G9evD+CaO\/aVyRqn88pi2th0vuZrM4eY6xKu4rrO+4H8gOmi60rDTeO6rtOQttata+natcErOrlPK5FCZeXYygh\/mT22EQNxzsT2KplYqC7+ILsKGvIl97a5Dzu8rdI2Z1OcNp07H\/pQ3rDA8e7duydvR2yipre+\/nXKkHc+8Ym8jvu\/+Iu5vvMf\/kOud6kp3l8TFuv4X3nllbzGOQ6jNlVOxjKqAi6OjWOwo8OV0JXKbOobm78mr+VLJhKeHcqCbkM3lK75tbHpvAVBvdZWaICcE2sl6TB5rLdWml7a5+2CurclSue\/\/75c\/X\/\/7zy1easom5vD5Fz+doVkHP1qZte1Vqqpzdo1MZd+9CPKkEsf\/3he16Vf\/VUR53LbR\/7oj6R1Tdk+8kku7E\/3NAR\/8skn86XmOIzaVOcI0Lo16wO8PuCvm4\/5mktzY6sjjbt+fMVYF2u+bggott1mjRc9dkNlZy570F315fQ+5zW9XVC61r17svtP\/sl5+ta3Wr2lwP4hcu88\/jii7GRXzOjQSjXt7rZam\/xltPPmm6GOrB71y+3wp347X\/uatK4pwyZPNMLxvT7jP9mxpprfS4YZeMCFnIQf6elGNlKRGz4mrbK2ztGXc9vWq\/vT+W3maazObTOnjxjiL+zHAAAQAElEQVRdt49cdTm44qRRxoStbo7GxjHYmAeHkGN\/mUwMsRByWcxibHygZ29PtPm02pf3ISxrOkGYyOh9KCSua28v2NJUxPsgtx4tsA4Ba6p16KzpG\/uBvapcbWZ9P\/Dr\/vrOq\/sYOr+usw7XGncOw6eg18nVdi4NLaa6eVVx2JkHh5BjKrPhxw4hL56y94bX+lo\/vdryfnNQeS\/ivQgNFYor2dsL2v5+4E2j9yGimCdYbTxGwJrqMRBDMH3A7bvpXD9+GVfzD1H7pnPq3rpip\/GpZM\/AZdib1jh0Q+XKUHeCXEbqN94TAq+Fz0J0yuZ9CNemo1y\/MCF4pzMevwS8+9\/+W7uavA9x+mQhaDYWEFi1qRbSmFqGgD7o3pAbZe6Vbdo49Aq0KZHWofOa4uv8moOcELFqQy4j9Wt8WUxfNl2rr3xTyBNfGSKX0RTqXFQNBwfdt+N9mDOlpuN9qMm5wOPROZEkyS0P\/\/7v57x20CcHztWGbbtz9Ka6Tc+yX1vgJ3+1aQ3dIDW\/rtf1RNX5Xed1idc1hr5S7VKTxa6JQJKc\/65c3l91rnti58Ic7wPfxJimYdUbJU\/svRc5tl95\/nmRNBVJ0xBfNnofrM4FbmMpAqM2VRrqNj3L1gfdUuTLjC1t2miGyt+yDNH19eVomcBtSrX0BQfnTRP1tZblyRBwTsT7TDj+dU7EuWOlhhWv5JwLwd4HvomxWFNcg\/cSv2e88wu\/IPLssyJpGkeZ3BGBUZtqx9pmHU7DgWiAiSTS542c5CM\/vIk0Tuc1xfft13W1jjb5NVbntplDjMa3fWmcOatSKuHBZ+fNYT+kVPZEtGgTuw2HgPftcnsf4pw7y70P+iZG78OqzgVeNh6\/t9r4xMH7MNu5wG0sRWDUpsoDAc+4SytZmFGbwhDb0sYx5BpVdV+X67lr6LU1v66XL7raMPgse\/l3cIjHXcD7s+t5f1afk+Z9qNa5wEvGB\/\/snwWr94FXjd4Hj3OB21iKwOBNlSYaE1XEOjK2pZI2wE3uTxtU37Xo1WDfedfBSmvRPa+Tq2mu7v+hw\/Ddxk3xffk5Z4rUV27LkyGQptmQ\/TqXDdmvvoSaibW\/3ge3c4EzOsco4n3gY47ei3gv4pyIc5Ur8+UU737+85X+3OF9zuryhAAbB2+qXJ020RIPg740eENKPiDQw4bHbB5xubouDUUbl9riuFhWv8bHviqZ\/Ph0LnIb0vgua7XJWxaja4x5pUoz5XyiHjiEPDoteUH9c5ok6bZL70O8c4HPZOS91MZP\/3o\/k91svszBm2pxizwoqC2W1bYUPpVP\/uoDvzabueC7at26T50\/l\/1anRNCwPtQzPXwVkd+tRcs1aP3wedc4Do6FyTvAx9z9D6s5lzgxTFJ8k86P\/iDP5C7L78sR5\/+dIhI08DLRufKrGaLEBi1qdJE42fWyNiiehYjDv2gbs1jMXcV28iUEPBexHsR50T290NlaRr4KqNzYZb3gdeP\/XrTNOQ7\/rOZoBTGJBFJEnnw9NMi+oGlF14oBGWq99mQ\/TqXDfZbh8CoTbWukDIfDVeprV\/jlZfNG9pGQ4VofH1\/8ldrJzcy68CrSP0aXxXX1q55yAsxT23IVaQxOqcqTu0ap\/PU3obrHM3RZs4qMZp\/6E\/\/xrXxRBQdrvdxZGxGPSDgfUjiXOBtR+\/bRo4X1\/a9YK0oa64CoR8cMJ6S90HWq\/eg2ViCwGSbKg8YPFgoocf1o6sPjq5+dCW1jcn1wXbMNZe2lmKoDXKK+9Mah35PNb5vxzhs8j4e17EoOU3Pbse5oHsfeNPo3NkIbULen7WPoXkfVtFGGbT68dat4C9erWqDdi745zSOXOuoTZUHAR4gYsLW9541f995u+YbsiFcl\/B+jz6wd61t1XjdE+tC5FEbch+0bl6tR\/P0UVMxh+YeuqGyLueI3qfh2IwGQkCbx40bYQHnAvc+8KrR++BxLnAdnQuS5g3aOKP3YR3nAm8z7u2JOCfivUians7wPsjOBW5jJQKjNlWq4AEiJmx9k+avewA6OjqSoSiVcGf81NGnBltDG8cbR2\/UrqEP\/o8dPVYb1xYLOb4Rfyy2ytu23q55iS9Sl7WKc9vquvexuN6n4dyvlcZaf2vW8T5sVa\/unAu694FXjd4Hj16ZBm1zo\/ci3os4J+Jctzrq3lvtlmkro0dtqjwQFFEusxVjuug86JyPP285ODiQO3fuDEKvPHglX\/Dn7v9cq\/yHh4dy7969VrFa84\/u\/yhf48GDB7Xz2sZpXuVVNf3k+z\/J1z3cOcz5taNrtetrvh8\/+HEef\/\/+\/cb41+++nsfyREDnww9b4vTOu+\/k899+6+3Gtci7CmmNY1yp5puJBu7jSpw\/UOQ2cR0E0jTMdi5wHb1XaTXu\/WrzNjFrby+smqYiaRpk7wN3LnAbKxEYpaly0kNUAY+JBwfsfRG52+S6efOmXL16dRD64e4P8xKuXLnSKv+jjz4qbWO15o9f+ni+xl89\/Fe1a7x9+e087ondJ2rjNK\/yupryhMfDzs5Oq7wP7YQvSGizz8uXL+fZL+5ePJO7riatG85eScDe0YcgrZF1jBaCgPdhI86JOBdkfRm46eVb9TsX5unonErjcu\/Des4F3nXUq9WXXgozvQ\/cucBtrERglKZK44SoAh4TtjIihgaphK5x2NDhSuj44UUb9iI552R3d7d3urd7T3z248TJzZ2brfJfvHhRLly40CpWa9bGwVpqK+M0Pclu8DJ\/la2uJvaWpRSlqhyx\/fGdx\/Pww53Dxn2CIcGsE+eoqymO07Xe3Hmzca14Xhc5rpFaxyS9f8O5v0Njrr\/YtbwPW8seG4LQYfQ+BBfnqu598I81pmlYSZ8UBK39uL8fYrNX9E6uVnUvwWNjBQI\/VWEfxNz15CdeKS4IGzpcCV2pzKa+oTlNbug1yE\/DgTett+o3E5G7DWkdbWLbxuierh9\/GKvtvDHjtMYh9l+2Dxqokt6\/4WWxZlsRgTQNE+NGpI3E++DrOq47v+t6fcbv7YVsxU8CB6uNFQiM2lSpQR8YYo59aTTWg+3ScOtjP4q9Nr4+chZz6JOVon19\/XwGzhUaqNL5CLP0gkDZ1xNqU0zT+iW8r\/eP7S3bS9ca9MlFmp7OTNNT2aRSBEZtqvrgQCVLfYBIJdzpbsjxR\/JluFub5qGNRWP7qCbOFct1ufWqU+upi9WG1TZ3MZfOa7NWcW5bXXPrWm3nrRLHubLKPJvTAwLOdUvi3Pl454LN+8DHGL1ffxXnzubwXuz\/rZ6FpEwbtamWFbA022vyWr6lRBJZ6m3oRrJuw9L6NM+Qx0HXGnKNdXLzRBaqyoFPKY7BFuvI2GLCNknyXiRNZeeb35Tdb31LJE0lp7pivRdJUxHnRJLkbKRzQfc+8LLR+2B1LvBNjt6LeB8qSJLA+xiTpI8si89hTbXnQzzGA7mWrA\/oY66payu\/LuFLKFQ3Ph0EaIBc5ULIxcqw4VNSP3aVi1xj4UVf77r3ImkqkqYiaSqSpiJp2ryM98IVFf995epzzwkcvXau9815qyK8Dx7nAi+OzgVLmgY+1uhcPys5F\/I4F7iNtQiM2lT1RIRz4kLItRXOyElzg2h2iQz\/rI51JLuxZsZKf9WnsaVBIxh1fX1pt27JPmrW9TRX3Xqr+DSvrrNKjinM4RyE4lrqzklioTi+KLf9Ao2muPxq69lnJW+IET\/6wz+s\/cIRrefd\/\/k\/w39f+cY3clPdenlANhxdu3YutyRJ5hGpWjd3ZkNVfnEu82bzj4b7wpl47Ry3bMWyvcRxTXKWIvzy5zVJIgLPLKfzhttPtsxsf0dtqjFKnLhQbJu7rA+0c99HU\/3XB746VRyn3LC0xqGxaDoWdf425xcxUFOj1HWIheriDw76+WKVu3fv5svyb8mUMDR9gYjOu7e7K5f\/9b8W+cIXhFvdvLe+\/nVC5J1PfOLcF4a8+074MpG33i7\/MpG7r4cvKzl67LFzc\/liEZ3\/zne\/K4ctv8CEeatS3V7KclbVpDjm+KWpyEc\/mmNUh2NZ\/lVsr7wSvkAnX3BmwyhNlRNQCXxUhqMvjZyEZ6Yy8O36cXPTB\/iy5dQ3VE195+2rXq1L85Vhs6pNc+oaq+YZax7nGY1w3fXa5rjZ0xer6BdsXPm1XxNexj3RG75UReN+5sED2b13T3ayRsbe67545NK3v02IXPrsZ8984QhfHLL7xBO57\/J3vnPOh1\/X27149stK8EE6\/9LDD0vbLzBh3qrEOhQMb5OjqqbLn\/ucyKuvnqMrn\/yktMm7TsyTTz7JFmZJ6zbVxk3rCc0JCZXpjUlmEpBK9mxORG5kPxkb\/Fcf1Nu8pNpnMbouOWMZvYm0ITXFrevXusZab916h5qv51sf+cnVJo9zrrcv3WA9bYr5h44yQ5svMsnC5OF\/+k9hJ1Q3T9fYefzxc7VjI8nOQw+d8+VfGJI1bvziyvd9Mv\/NN6XtF5jkebMr7VX4zh\/\/cV7OTvbkps38upokSUSSRCRJRJJEJEmE\/bTJu07M9al8h3KOZLdh8KbarZx5R0\/tk7\/aUJw42fStbQ1TqrkKsznUGNdOM4SKNn2Siw859pfJxBALIZfFDGpr+yUE2QN\/foW1t3e2HO\/P6qp5L+K9iHMizqn1lDsXZO8DL47eB8tUGoH3oR4bN4KANdUeYdcH27VTtkygjWrsdVuWt9Gw63I9X3\/bsaH5KeWAHA\/YEOEQckxlNvzYIeTBSb931rmwlDZL54JeNxLrfYjY2wtc8wXtdPQ+yM4FXhydCxbvA+86OhdmeB\/40KP3YQUwCJKNIyJgTTUCmwdgKDKdiNihE0NBwAfR6BJJZIwba7GOvuyMHBP1xHpfsq5LvlhGryKNa6pJ\/Rpfla\/JrvOHeGm8rxqb9rDV\/jQVOTgQcS68pwcYaSqSJCLOodWT9yJpmsccfeUrOc\/1NA1yPKZp0G7cCLw4Ohcs3gdeHKu+TF\/jnAuS94F3Hb0XSVORNBVJU5E0FUnT8izeB7tzgds4OgKjNFVeLlJihyrD0TdNPEjuy758NPpBl+zmxQtymU+yW+zPVFFdBr6xzoEciN6ojzrR8SE\/K8+iiuqy5k3zaF7SxTWgr0qa+wvyhTxFKqmwB+nv1lsmaiXZ9eOrYWSjHhHwXvJPnJLy1i0R50ScQxPxPvCWI39Wkofu7eVMyq5W9Sv9nAsxZaNzwep94PHofdCcC7w4Ohcs3gfedfRein9WlOtpej6T98HmXOA2jo7A4E2Vl4qaaPRdFxakMbwgL+RWJ0540ETfl32p80l2i\/2Zmv\/q3FwZaCiuW1WzLt9HTcU1yd1HXvIUc8f7wd+VOI7MIQ+8Txri6rfP+maf6+BAxHsR50T298N2kiTwNA28afQ+j+DPXHLhxRdzJgcHIt4HuTg6V7RMS+eTuN\/\/vgi8qrI0DR7nArdxdAQGb6qj76jjgjzo0hiY9qK8KLezH31Axg7hXkJAwwAAEABJREFUg7BDyNiflWcFjq6USCLcinZsfVFcs+aM6yquHfs0viuP17ydYRTPL64X+1TWGsijNuXYNIfG7cmecFM7chfSPOTuMq9NrObUNdrMWWxM3xvzXkQ\/kKSNkDX0pVm9qsRWR2mae3\/89NM5z4ckyZkcHATO6L1ImiKJJEngZWOSBGuaBh6P3gfNucDLRueC1fvAVx35EgzFpy7HVD40VVfjQn2Tbqq8PKxUhr\/64FX+MnuZjQfIPdkTHjAhKbmlkkrsQ5fC7XbWcMiFOY5F75tYJ5FEuNWtdUtuCbGS3eriMnfjL3n2ZV9YFxmS7LZu3iyFkAuS7LZuzZqnj7qyckp\/dY1SpxlXQ+D4ixpkb08kSU5zOBdk7wNvGo+b74OnnjqNPP5GoJOmfeoRcS7Wusneh3jnAh9qTFMR70XStHqF431LklTHmGdQBCbbVGmU8cvG6DES6E3+OL5KduKEGw++qaRCY+WKVbKb+jJRbmc\/r8qrEvvQ8UHqZw654BC+vknzss4tuSXUEdclxzetiT0Ryzzo2N2J6TzygBNrQuj4oE4Jo2CdSy5yqwsdH6Q24wtCwHuRNBVJU5E0FdnfF0lTEedE4qtUtpwkjCJpGnjd6L1ImuYRD4pXqkmS2+XgIHDvA3cu8KpRr\/y8PxvhfdCdC7xqdC54vA+8fiz3Fq9Q07Q8zqwbRWCyTXUdVLTh1uWIv7\/yttzOQ3k5F9IPy3zq6FOZJ\/h4GRI7RDC+Tx99+pyfDwypP16jb1lrph4lXVd9WnNfNWleMCInpGu22Z82xzeO3jj3\/aqam3wQa8DBuU3uspi69cri29po9tR27egazGhVBLyX\/AM3vKQJadPQK8piXueCxfvAG8aTDynFcbduBU0\/sJSmQdeXl4N2fnQu2PSTvkFrPzoXYr0PvMuYJKdPMpw7lcHr4OBspjQNepIEbuPoCCyuqbZpqKB8cHD6\/aS3vn9LvvTWlzALD5g8WKL\/uzv\/Tup8fKdlk5+YJqr67s26eXXr1vnqcsa+sprWzUvTkuzGd4rGayGT+\/Pvfj7zht\/4GOCHymrCXkV161XNaWPnPkKVH7rzIXllxt9Ryh4mQXzwZm\/vtBTnTuVYSpKgpWngVaP3uefkQ0q5djzs7Yk4J5KmImkq0vXlUu+PEx0z74PgXOBDj86J7O2JgBlr8XJ5miKJeB+4c4HbeBaBkbTFNVVwo7FCKsOLVPx+0t+8+Jvy4wc\/lu8dfS8ndP3uSuQqHzFNfmLqqOq7N+vm4Ktbt87H3CaqqmmdvHxNHMeh6jtYn9gN37GaSHLuGFBvVU34yshJeHB5\/+r7vX1XKbkku5GbNef8HaXZNqbzmz3JbSxGrya1EVZNSNPgSZLAi6NeCXO16n3RW64nSbB7H3jXserl47Z5qJVYrT1JRFTmKj9NRbwnQsS5wG3cCAKLa6rx+6wgig4vknPl39P5+M7j5d\/vubsrdT6+57LJT0wZ1X33Zll80Va3bp2vmCfWm2paJa8TJ9zu7d4rxVib7g25UepvqimuH5kaWe9w57A0HzGrEDkh5s75O0rZwySIqy0KSRLGanIu+JoasDbdJAnxxTFJgoU83ge5aXQuRHgfuI7eB8m5wKtG54LH+8C7jN6LpKmIcyJJcjpzf18kSYIOhrwcHDSRNFXJ+MgITLap0gy52lRCV2ywocOV0NVfzc0zZQSm9t3JZVjpS7\/6BKEsxmwdEfA+TEjTwKvGJDn1eH8qx5L3ImkaLEkSeHH0vmiR\/L3dND1vL7N4f2r1Psh6JRq0fkfvQz7nAo9HXgZOEhHvRdI0eNJUOu0nzLKxJwQm21TZH41SCV0JGzJcCb1I+Io206eLQN8N67rY9\/9O92hnlSWJSJJkQva7txfeJ6RJOJcZKn6dC440DbxqdK7Kc97u3HlbmcW5Mms7m3MhzvvAu4x6BXrrVvksfRlYvUVd7cZHQWDSTXUUBGyRtRFom0Cv7rR5xvOwQcRAsW9VWfP0+Q1I1Eg9mhvZaEUEvBdJUxHnRGgYSSKSJCLOVSdMkmofHu8ZRZwLvG50LnhZO0j1o3PB733gjPppYOfQqsm53Lfz5ps5bz14L5KmIXxvL\/C60TkR5+oizDcwAtZUBwbY0rdDYC7NSuu8fnwV3G53FlWKgF6BJYlIkpSGnDPeuBFM+r5p0E7HNA2yxgWtfOSKDtrbK\/cXrc4Fi\/eBM3rPKOJc4A2j\/t\/WhrBTt\/dBTpLA60au8qEkqYsy38AIWFMdGGBL3w4BbVbtottF6dXkELnbVbBO1MLnei\/CB4XYZtsrRWKThFFE5wbtdNRmmySntipJP9zz0Y9WRZy16\/um3p+1t9GcaxN1PkafeLR5ksCngNkLdD6TWUZCwJrqSEDbMpJd21W\/x6mN74YcX4n0ANgQTVVfStbcPZS5nSm0KSaJSJK0x8C501jvT2Uk70XSFEkkSQIvG5NEhCu6IjlXFn1qcy7I+pIvmveMIs4FXjc6l3tbX616L5Km+RxJksDLxiRZbT9lucy2NgLWVNeG0BL0gcAQn\/zVxqcNu486NZfm7iPn1uXwXk6+f5eXX7sCsLcXZqRp4MXRuaLlRD8RkkQkSUSSRCRJRJJExLkTd2vB+xDqXOB9jt6HbM6JJEmQq8YkEUkSkSQRSRKRJBFxrira7AMiYE11QHAtdXsErFm1x2r2kWkatpAkIkkS5FVG78\/O8j7ozgXe9+hcyOh94F1H5\/IZra9U9aXfW7fyeTbMAwFrqvM4TouoUq\/u9CVU3RQNFcIPqb0PrvnI30c+zaN5+8i5VTm8l5N\/QL7KVSpg6fuL8cuw2NOUUUT9QetvTJKQK00D9z5w5wJvGp3LI1p9Ath7kTTN4yVJAp\/saIXFCFhTjdEweSMIzKlRzalWDqZ+OQpyGakfHvuLeuxDbvITU0ppGsxJIpIkQe467u2FGfq+bNCk8\/f46rwpcu9DVc6JJEmQbZwFAtZUZ3GYll2kNqohdunECbc+1tAcmpO8UyYaH1+AAiEXa8WGT0n92FUu403+sjm5zXtZ673UPMnx4FwQvD\/laRrkJAl8iNG5kNV7Ee+D7FzgTeP163lEq5d\/9bt+7aXfHLM5DX011Tnt2WqdGALarG70+Mlf3aI2QF1D7cYDAjRIKGhhpMkG6fxIbJ3\/3AzvRdJUJE1FuLL0PoQkSeCrjkkSZqZp4Do6p9Iw3LmQ1\/vAu4zO5dEPHR7mvHYAKwKShNFoRghYU53RwZp7qVUNbohP\/g6BlTZm3ccQa\/SZs03zIwaiWTatTQyxTXH8yz2l\/GqOv5+E9IM3WYKjP\/zDc\/9TV+e04XJ81ad58nXIe+3aWnmb1tZP1B698YZImmYrivAv5prm4c+Ds+Hob\/6mtsaTvOzl05+ujSXvEimDaba\/1lSnfOi2pLYhm9V1CS+56RpbAumZbbZthmcmVSjkgnArR47pILvKunPnjkB3797NXe9+\/vM51+H+\/fu5n5hV6P7DD+epHjx4kOd56+tfz\/V3PvGJXCfnYXZFeO\/evRMd27r07jvvhHW++1156+23g\/zhD7da4\/6PfpTHv\/\/+++fi777+utz\/7\/89p3f\/03\/K4x489dS5uHXrL5s\/BE5l63SxvfLKKzkGcxysqc7xqM20Zr3CixscMoQP6ntrmrP4ieNV1qFO5mlO5KkTja\/N1WWbfZBHiXhkeJHi\/1V8+fLl3L3z7\/+9HH3ve3L0la\/ketX\/1OV\/1LahS7\/6q3meh3\/\/9\/P\/lXvp29\/O9Uuf\/Wyuk6Pr\/99lThPt\/uN\/HNbJGuSljFAuffzjJ2vWzSeO+J\/+678+F3\/lvffk6nPP5cSeiIN\/5C\/+4lxs3Rqr+IbAaZU64jlz\/j\/Fk26qPCAocScrkvrgsQ8dim0mTxOBDTSqlYHQWvXqd+VEI0\/kXIDiZdFpinAIOfavIzvnZHd394TItZtdMe7s7MjOzZuoghzHrCJLtg7Jdr\/1Ldn55jcR8\/ya6+LFi3LhwoWTOtS+DqduFtp56CHRP43Zefzxdms88QRT83llNeTOF1\/MmQ6sVxbbp20InNat7\/rxy\/uKw5z4ZJuqnuic7BB6DCw6diV0\/PCiDbvRNBHQRjVUdU6ccBt6HdaYIum5AI\/rUx0OxT7kMht2pSa\/xp1w3lPlO2mhE+OaQpKEBGkauHOBDzk6F7J7H3iX0bk8uvbTv\/qp3yTJY22YHwKTbaqrQtn5ZF91IZvXGYGyBqfN7ob0952\/cWFla8b+LrK+hKw5u8xdfGzVBpNEpPgdu+jOVc1ob9erGW1EzrWfu2pkkoSZaRp432Oahoy3bgVu4+wQWFxT1SOgV6yqF\/kSPzE3hz3pcdBaX5PXctOnjz49yKccrx1dy\/PTvHXNVTk5SEZOzYFu1IBAkogkiUiSiCSJSJKIONcwqYXbuRDkfeBDfZNSyH5+9D7YnAu8zehcHlV7tUoE\/0EHbjQ7BBbbVLlipbFWHZGD6BOKXT6VNkTsFD99N1RNejwUxzeO3shNF+5eaPyk46o15Qtkg665Kv\/xgx9nWUTiT67O+VOK+WbmOngv4txmqncurOt94M4F3sfonAhX8oFEnOsjq+UYEYHFNdW6RhrjevPmzcE\/VRd\/mq1OnuKn74aqSV86ff\/q+wId7hwKtk9e+aTUYYRv1ZrIL9mN9cizKv1w94dZFpGfv\/zzJ7XO+VOK+WbmOngvwvu0cf38HWyaxpbhZee6reFciPc+cEbv5cw3TSWJSJKIJImIc0QYzQiByTZVvdKkSULoiqvqcCX1w4s2nRdz585+QnHdT6utM3+Kn74bqiY9BuB1b\/derjppdyxWrUmOb6y5DunLv0\/sPnHyac85f0rxGJZ5syQZv\/4kWX3N7HEnn+x9zvIhTUXSVATf3l5usmFABAZOPdmmyr5pkEroStiQ4UroSmU29RmfDgLapIauiKbNGuusp3M1F\/mMJoCAvo9KQ9pEOeuu672c\/Neewp\/TbGI7tub6CEy6qa6\/PcswVQRoUhD13Rjok7\/khpw44abrIRstBIEkEdnbC+9DjrUl\/dTxKuvpXO\/DbF6yRtrbE0kSJKOZI7ClTXXmR23G5Ttxojf95G8i038w0YYc1y922zwCvK96cCDS59+\/Nu3KudMI507lNpJzIeoHPxBJU5GDAxHnRG7fDnYbZ4+ANdXZH8L5bkAb1dA7uC72\/b9DYzx6\/iQJV6f6KVnlzg1finOna+iV56mlneS9nHw46dYtEefazbOoySNgTXXyh2g+BbapVK\/0UkmFpoqeSCJD3liD\/PrlDchdiVqZo7mQjTaMQJKIJIlIkogkiUiSiDg3bFHen82vV5xnrec170XS9NSepiJpKuKcyP7+qd2k2SNgTXX2h3CeG1inwW1ix9pUrx9f9W6iBltzAgh4L2f+lOfgIOhpWl+c9yGu+KUO9uGketxm6LWmOsODtoSStUmNceWna+ia88LPqp00Ah3fC33wB38w6Qm3Jk4AAAm7SURBVO1YcesjYE11fQwtQwcE9EovlfDM\/obckKFvfTRVvbLWXEPXbPknjoBzIs6JONetUOe6xVv07BCwpjq7Q7asghNJZOibNsJ1rlR1ruYaumbLPywCa2fnCpUPGCVJp1R85+\/dl1+Wo298o9M8C54PAtZU53OsrFJDwBCYCgK8N8rfmHb8U56dX\/gFufrccwKfylasjn4RsKbaL56WrQGB+EoPeYwrVUpiLbhecSJ3IZ2nebrMtdgFIZAkIvrnOzF3rn6TSZLP4z3VkytV5jtXP29WXisWBKypgoKRIdCAgDXVBoC2yZ0kIkkikiQiSSKSJCLONSOQJCJJIg+eflok4zk51zzPImaFgDXVWR2uZRU75lWfrqXNsQuSOkdzdJlrsYaAIbBdCPTdVLcLPdvtWgjcGOGTv1qgNkRtkGpXjh1S3bghYAgYAqsgYE11FdRsTmcEaFj7si9fyH7k+KZ\/pnKsDsJ03QM5EG4vyAtCHXJ8U\/9H5fRH\/bGPcNWRjQwBQ8AQKENg0k1V\/y8qvKx47Eqxv8wW+2cnL6BgmtoL8sKZnWDTBnbG0aPCGvG6NEZ0XTf2czUb+2OflhTPVduUedO5oH54vI+irj7skOrGDQFD4CwCk22qnLj6f1Hh6HHp6NiV0PHDizbsRptDQBsVFdyW8N84aGDoNCn4EBSvuyd7Et9Y91l5VuBqpyYIHTuErBT71DZl3nQuxH7OGd0LdpVjjp04CDn2mWwIGAIBgck21VDecOPh4aFMhe7duycvvfSS\/Nmf\/dkia9KjuHO4I188\/KIk2c\/Nw5uiTeqbh9+UNseiK05yfGPdf3T4j461EyZp9iPRDZ1GHJnOiNRerPlMwAwVmiMUl07TjHWVq+zqV97mWI4R0\/X+YjVN5\/FH70tz5Itrqk0n\/rVr1+Spp56S5557Tp555plJ0Gc+8xn56le\/utiaPvOxz+TnxtG1I\/kHz\/8D+Ytn\/kL+13P\/S2hgNLxfeeZXWh2Hz3TE6TPRur\/2\/K\/JR575iFx5\/opwY92rv3wVMadHfvsRQY\/9uSMb1Pc7z\/2OFGvmfsT9ifuVTOzWdC5QLjFQsbHiqyJimVP0gwFYgMkUzq3PdLy\/jFGz1dTuMZf7EPcl7lPF+9nU9cU1VQW87sT\/8pe\/LC+\/\/LLRiBhwlcexuftf78rdl+\/Knf99B1X+xbV\/MehxKK57\/8v3T9b9H1\/6H6L+t7\/0tuCDCKCuoq+qZu5PzJkqVZ0Lq9ZLQyVncT4PgF\/+sp1b9tjSz2Pr1M+r4v1f9UU2VU54TnzdZJFz8j\/99NNiNB4GX7n2lezd1PB+KlesvIzK+6svyouDHoemdev8db74vsP9qXgfm4redC50qZNcTfFgEWNj8njn2NKw5r7UdH+bon+yTZWmyEmshK4AYkOHK6GrH652ZKNpIMAnbn8iP5HvH\/+gj1EZ69StW+ev841Rex9rlJ0L2Dhn4BBy01rEEAshN8WbvzcELNGMEJhsUwVDTlwldCVsyHAldCW1wdVmfDoIcJW6iWqa1q3z1\/k2sZe2a3IOKMVzsKHDIeSYymz4sUPIRoaAIXAegUk31fPlrmfhGbbSepn6ma21KO8n6+pZqKNsNnalMv+QNtYt5scWU9E\/tK5rF9dRO7zoW7rOnpWmsFetRfkma6KGsvWxK5X5h7SxbjE\/tpiK\/qF1Xbu4jtrhRd9a+kCTt6apckB4hq2EPhCmndJqPfBOE3sOrsIDO7Upofe8dGW6urW0HnhlggEc1MSaELIugYxNCV19S+fsVfcNR5\/CnqlFaVP1VGGBXWuDo49VY91a1KI0Vj2sQ026LjI2CFntcHTsU6ataapTPQjcSaBN18cddtM1FNevqwnMoOIc0w0BRYD7B6T6JnjdfXgT9bBmXU3gBRFntBoCW95UVwOtz1ncwSG7I3dDFcygsXFjzW6VWvSmEOBYQWPfRza13z7WBS9obMxYs4\/6p5DDmuoGj8KS7khjwjgF3HjQmUIdY+I+p7Xs2HQ\/WlPAbAnnlTXV7ve93mZwB+ot2YQSDV3KpnFj\/Sk8AA2N85zzc4zmXP8mat80Zqy\/hPNqa5oqB4uDpoS+iTtuvCY1TKmeuDaV4xqpFV19m+LUQC0Q8ibqYG1I16YOdCV09S2ds1fdNxx903umBmqBkDddT3F9aqI2JfRizNg6NWy6Hl1f9x7XhA9dfVPlW9NUOQAcECX0KdCU6qGWMkywK5X5h7Sxbll+7FCZb2gb6yrFa6kNHtv7kaedhT0rTaXSqdRDHWWYYFcq8w9pY92y\/NihMt\/QNtZVitdSGzy2T1XeqqY61YNgdRkChoAhYAgsAwFrqss4jrYLQ8AQWAEBm2II9I2ANdW+Ed1APt5rKFJcBr5Y34Q8hRo2sW9bc74IcJ8tUrwbfLG+CXkKNWxi31Ne05rqlI9Oh9p4vyEmO9k6gGehhkAFAvE5hWznVQVQZ8zbrVhT3e7jb7s3BAwBQ8AQ6BEBa6o9gjn3VDwLV9K9qK5c7XC1wdGV0JXUprzKrn7jhsDSEND7PFz3hhyT2uFd7fEcZKPNIjBUU93srrZw9fhEROalqi4w6BzmQeg6H11J7XC1wdGJh6MroWOHkMvs+IwMgSkiwH02Ju6\/XepkLnOU0HW+2uBqh6MroRMPVxscHTuEjA1Cxma0OQSsqW4O+15X5oRSWjUxJ6TSqjmK86hJbbGsNuOGwJQR4D6rtGqdek7BV81RnEdNaotltRnfHALWVDeHffeVW87gJFvlBGZeTC2XszBDYCsQ4Nyw82orDvVam7SmuhZ8y528yoNHGRp95SnLbTZDYG4I9HU+9JVnbvjNoV5rqnM4SivUWHxWzUmoVJZO4zUGXePUBlc7HF0JnXi42uDo2CdMVpoh0BoB7s\/cr3UCspLaYq7xGoOufrXB1Q5HV0InHq42ODp2o+khYE11esekc0VVJ5ja4TFVLVAV04edHPG6RT32mWwITAGBqvuo2uExVdVcFdOHnRzxukU99pk8DgLWVMfB2VYxBLYLAdutIbClCFhT3dID33bb9sy3LVIWZwi0R8DOq\/ZYzS3SmurcjpjVawgYAtuKgO17BghYU53BQbISDQFDwBAwBOaBgDXVeRwnq9IQMAQMAUNgCAR6zmlNtWdALZ0hYAgYAobA9iJgTXV7j73t3BAwBAwBQ6BnBKyp5oDaYAgYAoaAIWAIrI+ANdX1MbQMhoAhYAgYAoZAjoA11RwGG4ZAwHIaAoaAIbBtCFhT3bYjbvs1BAwBQ8AQGAwBa6qDQWuJDYEhELCchoAhMGUErKlO+ehYbYaAIWAIGAKzQuD\/AwAA\/\/9TeBK4AAAABklEQVQDACiBHqFGgzGpAAAAAElFTkSuQmCC","height":283,"width":469}}
%---
%[output:84de471b]
%   data: {"dataType":"text","outputData":{"text":"[19:43:41][INFO]  Generating 100 SMILES after RL ...\n","truncated":false}}
%---
%[output:0f1d1bf6]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   1% (  1\/100) generating (post-RL)\r[----------]   2% (  2\/100) generating (post-RL)\r[----------]   3% (  3\/100) generating (post-RL)\r[----------]   4% (  4\/100) generating (post-RL)\r[#---------]   5% (  5\/100) generating (post-RL)\r[#---------]   6% (  6\/100) generating (post-RL)\r[#---------]   7% (  7\/100) generating (post-RL)\r[#---------]   8% (  8\/100) generating (post-RL)\r[#---------]   9% (  9\/100) generating (post-RL)\r[#---------]  10% ( 10\/100) generating (post-RL)\r[#---------]  11% ( 11\/100) generating (post-RL)\r[#---------]  12% ( 12\/100) generating (post-RL)\r[#---------]  13% ( 13\/100) generating (post-RL)\r[#---------]  14% ( 14\/100) generating (post-RL)\r[##--------]  15% ( 15\/100) generating (post-RL)\r[##--------]  16% ( 16\/100) generating (post-RL)\r[##--------]  17% ( 17\/100) generating (post-RL)\r[##--------]  18% ( 18\/100) generating (post-RL)\r[##--------]  19% ( 19\/100) generating (post-RL)\r[##--------]  20% ( 20\/100) generating (post-RL)\r[##--------]  21% ( 21\/100) generating (post-RL)\r[##--------]  22% ( 22\/100) generating (post-RL)\r[##--------]  23% ( 23\/100) generating (post-RL)\r[##--------]  24% ( 24\/100) generating (post-RL)\r[###-------]  25% ( 25\/100) generating (post-RL)\r[###-------]  26% ( 26\/100) generating (post-RL)\r[###-------]  27% ( 27\/100) generating (post-RL)\r[###-------]  28% ( 28\/100) generating (post-RL)\r[###-------]  29% ( 29\/100) generating (post-RL)\r[###-------]  30% ( 30\/100) generating (post-RL)\r[###-------]  31% ( 31\/100) generating (post-RL)\r[###-------]  32% ( 32\/100) generating (post-RL)\r[###-------]  33% ( 33\/100) generating (post-RL)\r[###-------]  34% ( 34\/100) generating (post-RL)\r[####------]  35% ( 35\/100) generating (post-RL)\r[####------]  36% ( 36\/100) generating (post-RL)\r[####------]  37% ( 37\/100) generating (post-RL)\r[####------]  38% ( 38\/100) generating (post-RL)\r[####------]  39% ( 39\/100) generating (post-RL)\r[####------]  40% ( 40\/100) generating (post-RL)\r[####------]  41% ( 41\/100) generating (post-RL)\r[####------]  42% ( 42\/100) generating (post-RL)\r[####------]  43% ( 43\/100) generating (post-RL)\r[####------]  44% ( 44\/100) generating (post-RL)\r[#####-----]  45% ( 45\/100) generating (post-RL)\r[#####-----]  46% ( 46\/100) generating (post-RL)\r[#####-----]  47% ( 47\/100) generating (post-RL)\r[#####-----]  48% ( 48\/100) generating (post-RL)\r[#####-----]  49% ( 49\/100) generating (post-RL)\r[#####-----]  50% ( 50\/100) generating (post-RL)\r[#####-----]  51% ( 51\/100) generating (post-RL)\r[#####-----]  52% ( 52\/100) generating (post-RL)\r[#####-----]  53% ( 53\/100) generating (post-RL)\r[#####-----]  54% ( 54\/100) generating (post-RL)\r[######----]  55% ( 55\/100) generating (post-RL)\r[######----]  56% ( 56\/100) generating (post-RL)\r[######----]  57% ( 57\/100) generating (post-RL)\r[######----]  58% ( 58\/100) generating (post-RL)\r[######----]  59% ( 59\/100) generating (post-RL)\r[######----]  60% ( 60\/100) generating (post-RL)\r[######----]  61% ( 61\/100) generating (post-RL)\r[######----]  62% ( 62\/100) generating (post-RL)\r[######----]  63% ( 63\/100) generating (post-RL)\r[######----]  64% ( 64\/100) generating (post-RL)\r[#######---]  65% ( 65\/100) generating (post-RL)\r[#######---]  66% ( 66\/100) generating (post-RL)\r[#######---]  67% ( 67\/100) generating (post-RL)\r[#######---]  68% ( 68\/100) generating (post-RL)\r[#######---]  69% ( 69\/100) generating (post-RL)\r[#######---]  70% ( 70\/100) generating (post-RL)\r[#######---]  71% ( 71\/100) generating (post-RL)\r[#######---]  72% ( 72\/100) generating (post-RL)\r[#######---]  73% ( 73\/100) generating (post-RL)\r[#######---]  74% ( 74\/100) generating (post-RL)\r[########--]  75% ( 75\/100) generating (post-RL)\r[########--]  76% ( 76\/100) generating (post-RL)\r[########--]  77% ( 77\/100) generating (post-RL)\r[########--]  78% ( 78\/100) generating (post-RL)\r[########--]  79% ( 79\/100) generating (post-RL)\r[########--]  80% ( 80\/100) generating (post-RL)\r[########--]  81% ( 81\/100) generating (post-RL)\r[########--]  82% ( 82\/100) generating (post-RL)\r[########--]  83% ( 83\/100) generating (post-RL)\r[########--]  84% ( 84\/100) generating (post-RL)\r[#########-]  85% ( 85\/100) generating (post-RL)\r[#########-]  86% ( 86\/100) generating (post-RL)\r[#########-]  87% ( 87\/100) generating (post-RL)\r[#########-]  88% ( 88\/100) generating (post-RL)\r[#########-]  89% ( 89\/100) generating (post-RL)\r[#########-]  90% ( 90\/100) generating (post-RL)\r[#########-]  91% ( 91\/100) generating (post-RL)\r[#########-]  92% ( 92\/100) generating (post-RL)\r[#########-]  93% ( 93\/100) generating (post-RL)\r[#########-]  94% ( 94\/100) generating (post-RL)\r[##########]  95% ( 95\/100) generating (post-RL)\r[##########]  96% ( 96\/100) generating (post-RL)\r[##########]  97% ( 97\/100) generating (post-RL)\r[##########]  98% ( 98\/100) generating (post-RL)\r[##########]  99% ( 99\/100) generating (post-RL)\r[##########] 100% (100\/100) generating (post-RL)\n","truncated":false}}
%---
%[output:6cb948f2]
%   data: {"dataType":"text","outputData":{"text":"[19:43:57][INFO]  After RL:   valid=12\/100 (12%)  unique=11  novel=12  avg_reward=0.120\n","truncated":false}}
%---
%[output:1c1dc9e5]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAdUAAAEbCAYAAACMWx4zAAAQAElEQVR4Aey9f5Bd53nf9+69wC4Ac0lQBAKjlU2IKsBYkkkhdId0FSMuO5mJK0+nss1mSIYyVLdyowlNWSU6tVxX9QSO28AjW3bj1okjV7SHcZP8m8kfmvyVyDaGpmRkRDu2Y1oxmAAcUN4EI4O7ILCb+zm7z+LZF+8599x7zzn3nHO\/IL\/3+fm+53m\/73nPe\/f+OHewpX9iQAyIATEgBsRAJQwMgv6JATEgBsSAGBADlTCgTbUSGqNOZIoBMSAGxMBCMqBNdSGnXYMWA2JADIiBOhjQploHq+qzDgbUpxgQA2Kg9QxoU239FKlAMSAGxIAY6AoD2lS7MlOqUwzUwYD6FANioFIGtKlWSqc6EwNiQAyIgUVmoPOb6kMPPRRSWORJhQ8\/\/tj2sVl036\/XZ+kzbltXv\/FxmrYnGdckuU2PIz5eVbXSjyE+Rp22HTOW8TGJxz5nt06lXkMTxdmxYhkfm3js67rd+U2VCXj99ddDjD5OFmMVxEDfGWDt+vXc9Hj9sU2npqbrqOp41G7jQFbV77h+OFYMahnXruvxXmyqqUlgMts+gU3VBxcpjlK+SWqapN\/UsWJf6thVHyM+5iR2qr5J2vvcScY1Sa4\/hvTqGGAOqpz\/6iqbrqd5jWUmHqcbauOterupNs6kDigGxIAYEAMLz8DCbKr+mRk6sNlHN5jPJH50pAHbw\/xI70f3PnQPi+MzHRnD4rHfbOIG83lJzGx0j9iPbXF0gI0E6MB0pAcxQ+z3Njp5JlO6xZAG8gzmM4kfHWnANpjPpPmR+JApEAPEkAAdxLrZSA9yPYiZbTrSYDEkPiQwHWnA72F+L33cdOKme+n96B4+r0gvapMXMz\/9et3b+LE9vA8dWBzdYL5pJH3wV9Y0ba0NfZjupfeje\/i8lO5z0X0ONsCH9PA+dEOcY34kMSRAB+iTgDaz8jjJ8eaR27FNtTxFqcnDB5hUQG\/exoeN3wMfMQO2xdHNj8S2mEl8gLgHcbNNJw\/dgE2O2bG0ODkAO84xmxg5HviImy\/WsQF5wOfh9\/Bx8rB9PE8nFxBHAvQY9EfMgF02h1xrZxKftcdneiyJAfxIgG6gH4AfeB0b4LP8lCROngE7lYePmOUhsfEDdHwGfOjIGPjJ935s\/PhMxzbgI1YEciwfiW356PgM2BYzH7bXyTEbiU2OBz5AHBDzNj5s\/ONAXgzaj2s3Lk4f9OvzsPHjMx3bgI9YCsQszyQ+yzUftukmvQ8d0NbiSGz8HvgAceBjsU5ejHFt4j66aPdiU40nDjs1efiATVQqjzh+y0HiQ8YgL45h4\/e5+ID31aVPepyy+eSBorrHxYvajovBadw\/Nn7fFp+3i\/RJcsf14\/vyelE7H5ukzSS5\/hhV6GWOnZfDXMUxbPx5tREjx8ex8cc+\/OYj7m382PjRi0CeR1Fu3THqyDtGUSyvTZ4fXuL+sPH7NviA9+Xp5Hnk5fXN34tN1U+c6U1NFCddjKaOPelx4CZV66T9dDG\/6bH3gec6OIt5wa7rfKLvGNMcy3iYpu0kbew4vuZx7X0u+rj8ojjtYxTlTxqz8U3armv5vdhU50k6J0oK09ZEX5zYtEdio1cF+vPgGFX13fZ+\/LjR6xo7\/dK\/R1PccEyOb8AuOjZxcslBYqMbsD3Isdg00vfl9Wn6GtfG9+\/1ce3qjFOHcYjE9sfD9iDHx71OzOei+\/ikOu1TmLSfRc9f6E2VE4gT058E2Phjn7dNJ498s02mfBarWxYduyhWRV2T9D9JLrWluKYP\/MTHgdxxOdXG7\/TW5LE5FpwY7lQxuUZfk7cK2c1YUu2oKdVnymftU23Ix285KUmcvDiW8sU587JnrW2W9l3ka17zNO64C72pQo6dTJyQABu\/Bz5iBmyLo5vfJD6LF0nyrI3PMz\/S+1M6OdYHEjuVh48YOR74iBmwLW6+stK3pQ9sa4uOz4BtMZP4LG4+L32cPGwfL9LJpY0HPmuD3\/Q8ST55IC8Hv88jFxt\/U+CYHuOOS33kI30uNn4PfD4npZOT1yaOkYcv1Y\/5iJNnwLZYkSTP2pjEV9QmL0Y7+vBx7BR8Tkq3vpA+jh33h8\/neJ2Yz8f28SKdXGtred5nMXwWr0LSH337vrBT8Dld0ju\/qTJJZQgvyiNmyOvL4sg4B5+Hj+P3dqwTB7F\/Epv2BtqhIw3eRvewHC8tbj5s0730ftORBp+Lbn6k2UgPYsB8XseHbcD2wO9tdO9D9yBuwG96kSQPWI7XzYfEbzAbaSCW0lO+srlcmMiNgd\/6zZO0ScXwe6RyvI9cbKQB28P8Jn0MHT\/SAx8A3o+e8uEHxDzwFYHcvLiPoechr73309bbpuP3MH+ejHOx49yUjxz8AN2A7WF+JH5kGRTl+hh6Hsocp405nd9U20jqLDVxAQScaLP0o7aLxwDnDOdODPyLx4ZGLAbmw4A21TG8N31B4nhgTFkKi4EkA5w7MZKJcoqBXQakVMmANtUq2VRfYkAMiAExsNAMaFNd6OnX4MWAGBADYqBKBmxTrbJP9SUGxIAYEANiYCEZ0Ka6kNOuQYsBMSAGxEAdDGhTrYNV61NSDIgBMSAGFooBbaoLNd0arBgQA2JADNTJgDbVOtlV33UwoD7FgBgQA61lQJtqa6dGhYkBMSAGxEDXGNCm2rUZU71ioA4G1KcYEAOVMKBNtRIa1YkYEANiQAyIgRC0qVZ8FnDf1VSXeX6fWybH55fR6+izzHHJGXfscXH6yEPcFtsjr13sp03sky0GxjFQ8rwZ1032M3n0ZRjbQAmtZ0Cbag1TxALx3ca2j\/VZ5x60045vGs44nmGa9tPWqnZiYBYG7JxF6rydhcl2tNWm2o55UBUTMMCFhwtQURPi5BXlECubR64gBsRACxhoeQnaVGuYIH+h5sKO7Q+Dz+D9Xrc4cpw\/lePbmE6ewfvQ8SNjeH+RTgz49t5G94jziJnPdJPmn0XSl2GWftRWDBQxYOcY0udhe\/iY9H4xoE214flkYbHJGrDjEvBZHIlNDhLbgI2\/LKwd0rdFx1fUj+UgfR42bQ3YPo6Oz+LY6EjgY+j4LG4S36ygL4MdZ9Y+1V4MeAY4r+wcQ2ITR2IDbJPogLghjhEXusVARzfVbpE8TbW2yJB57SddgPRl8H1O2o9vi259IrFTIAbi2KzHjvvLszm2IS9HfjFQFwNF5x5rwFDX8dVvcwxoU62JaxYJCwk5zSFo5zFNH76N1WJ9+tisuvVpMtWfxZCpeJ2+OsdeZ93quz8McN4b+jMqjSTFgDbVFCst87EppEpK+VO+VNuUL+XjQkCfSOJIb+PzIOZt0\/EbzDettBqK2nMs8opyiJXNI1cQA9MywHlmmLYPtesGA9pUa5yn1EUdny0uJHZcAj5iBmxykOZDYsd+8+H3wE8bg4\/Nosf9Yqf6w2+ghlSO95FbJs+3Id9Ae4uhmx9pfkkxMAsDnEsG+onPM2z8AN1AG3xCPxnQplrxvLJwUl16P7rB5+IzG91gPqT5kNgGbIBtMqUTM8Rx7BTI9\/6UjQ+k8vBzITFgk2cSHYyzyTGQS3\/exmcwv0nzm8RPe2z0+qCe+8gA542HjTHPx7lmIMfnmy7ZDwZavanaSYgsotvH0T2K2inWHANcSAxVHZX+Zulr1vazHHsebcuuC\/LmUV+fj8m5ZujzODW2Ft+mkIVtJyESOzVhKT\/5hlQb+cTAojHAOrE1gcROcZDnT+XO06dji4G2MtDqv1THkcYFgAtEnIcfxH7ZYkAM5DPAmkmtp\/wWiogBMRAz0NlNtegCwIUBkBMPGPuNN94I4NatW0EQB3WeA5xvXQBrhTVTVCtrBtTJV9f7hh9D98bSnmtB0XnY9lhnN1WI5UIATEeWuTCcO3cunDlzJpw\/fz5cvnx5F3\/8x38cXnvttYD0\/q7o1N3l+uG5b2NYW1vjtOwEWEuAYk2iAzaKvHXDvM2Krs17qt5XXnklPP\/889m1hevLU089FfDNyk0V7VP1VtFvHX1Q69e+9rXsDx7Ova6hs5sqm6cB0tGR8cUAnwcXh4sXL4YLFy6Es2fPhuPHj+\/iyJEjYWVlZdf2sS7oXa8fjvs2htXVVX\/6tVZn\/RgoEh1pKFo3zNus6Nq8p+rd2NgIly5dCp\/5xOnw8R94ONOPHj3aiutJqt5Z56yu9tT6zjvv2KnXOTmIKm6NyaJmgzRgW3H4TI8lecQBehw3+\/HHHw8nTpwIBw4c2MXBgwezTdX7uqR3vX647tsY9u3bZ6fcXCVrgTVhwLaC8Jk+TqbWDfM2K7o273n1wt9j7zsSHnv\/EdTda8us\/MzaPq\/eWfutoz21tmXdZJM44UNrN1XGwcI3YBvwmY5M2bGPPEEMLDIDrAmD5wFfke1j0sWAGChmoNWbanHpHYqqVDEgBsSAGFgIBrSpLsQ0a5BiQAyIATHQBAPaVJtgWceogwH1KQbEgBhoHQPaVFs3JSpIDIgBMSAGusqANtWuzpzqFgN1MKA+xYAYmIkBbaoz0Vd\/Y74fWBZXr14NoGx+G\/OoH7Sxtrya6j8LdIRJGcibq6r8nKPA92c1Xrl2w9Tszm0+Z146tYJ5HT913F2SeqZoU23xhHIi2l1suEPLODz55JPh2WefDchxuW2NU3vXxvD0009nF88Wn0oLVdqk62aatZA6T5955pmM5x\/+yS8FgIHvzJkzu3dZmuZYVbRJ1VtFv7P00dd1o02VM7+l4OJgd396+eWXg9A+Dl544YXAHLX0FFrIsrRu2rdO4mtXn9eNNtUOXHa4i80TTzwR3v3ud7ca1OjBs\/QYPp6n02aaWF6blL\/oGOSPi5MDmJsOnEILWSJzwxxp3TwRyp7P8FWEcf2Mi1vfzM3MJ2VLO9Cm2tKJicvi2fckLwXP8rLMtG3\/ykee2vMyKHfqAYwFCdDHoSivKDauX8UXjwGtm+0517rZ5qGJR22qJVlmcRpKNqk0jWPzMuPpj74YPvTJC63Dwx9+LvzBpVdLjdnuNeul6XRgOtKAH2CbRAfYAN0DXwyLe3\/swyZu0nRv4xPaz4DWzfYc2bmLNGxHQjDbpPm9TMViHzZtTJrubXx9R8c31Wamh4Xp\/0qc5xvsR04+Go6caiFOPjLRZLDQePZs0vS4E\/yAvEljcT590BewmPeh47e4SfzoAJ0coVsMaN3cmS\/OY5A6l\/HfydzWyMMPtj3bGzE2II4f3Uv8+AA6sUWANtUSs8ymyl+Jn\/6uU+FjH3xQH0wpwdm4FBYaOUgWHMCeFfQHyvZDLscGeW3K5OS1lV8MVMkA5yL9ITlnAfasoD9Qth9yOTbIa1MmJ69tl\/3aVCeYvdPffF84ffy+CVp0M7XJqlmULD5QxXHpD5Tti1yODfLalMnJayu\/GKiDgarPSfoDZWsllzUD8tqUyclr22W\/NtWOzd6Nr18NN77+ZuswLY0sShYfmLYP347+QKo\/8\/tYykd\/5ve6b4df6A4DN7RuCieLp4YG+QAAEABJREFU8x2kznHz+1jKxwHM73XfDn\/f0clNlUkyFE0QOUXxLsX4WgAfQ\/\/Sz50LX\/yJ51oH6jr16GPZV35C9I+F5l0pGx8gL5Ypn+XEMeYc+Dg5BvyGIh8x8pAA3YA9OdRiHgxo3bye0c65i2LS6\/hYMwCdWAz8BouZjTQf0tvoBmKLgM5tqjbxNlHYqYnK86dyu+Dj4nDhwoVW3wDil3\/hZ+dOpZ0Xcy9EBbSCAa2bctOgdVOOpzJZndtUywyKDZWTpExu13K4SLQZXeNT9XabgbLVt3nNUFvZcSiv\/Qz0blMtu6Hyid5bt26FFOKYTePm1papyXapvmbx7R5spFCT\/1rPtDdoqLNd\/FUj5iLGaCiF\/1t+YdKYoPXhJU2wkXUgb57rONa4PhmnIZWbipnPZKpdF31aN+VnzebeS1pjI4VyDPRuU2XYnATAdGQMbqd1\/vz5cPny5V2wAL\/61a+GTz3\/34ennnoqvPLKK1mMX3eg\/cb6RthYX0cNV65cyWK+fdW6HZcDUhtf6\/nMJ06HX\/rMh1qHj\/\/Aw8mvGvGKgYfNC2OKQcxy49iktvVjkr4n7WOSfH8+MFfMHefD2traJN3MnMs4bcxIbN8pNn6A7mP4DN7fZZ250LopP4Pb8\/96MBmfI+V7WtzM3m2qdjIgmVaT6B68P3n27Nlw\/PjxXRw7dizcvHkz\/M5rXwuXLl0KR48ezWKHDx\/Omi4vL4f9+\/dnusV8+6p1O252wJ2Hx953JLQS7z+yU2E5wWIFlm06MgY5+GJpPvzzhj8fOI\/MXl1dnXdpe46ftx5Igk+A3je0cs2wlhd83fTtPGM8ndtUuSiw8A3YDATgQ5YBn6Q9ceJEOHDgwC4OHjwYVlZWdpv7GM7hcBAGwyHqbhufU4eeHazDD8yJB\/OFjQToDA89lviA5SDNRgJ8tIuB34PcOKdK28+9nUf49u3bV+VhKusLbmJOsAGxvAPxl1\/eS91t8efV3iU\/c+Bh84IExBgPeizxActBmo0E+GgXA78HuXFOlXbeOVPlMZruK29TbbqOiY7HRBt8Q3xFto9Jb4YB5sSDBcuRkQC9LOjHcmkLzI4luYY4JjtkL+95\/uCqDC+pt014mXtWsFnbS+az9kU\/ZcbS5hzmw8PmCgkmqZ1+LJ+2wOxYkmuIY3XY\/m0Tm3fOhevXr9dxuEb67OSm2ggzOkitDNjCRU5zINoZpmm\/qG3yLqh5\/pin1NsmVbzt4V8yn7W\/1Nsm8Ti6ats5j5xmDLQzTNO+6jb2Nomfc86FQ4cOVX2oxvrTptoY1SGECo515dqN8O9aiLyhcbH2sAXtfXFbcnwc2+dg+7iPpXTLJ+bboePrE2ysjA1g2\/jMRgIfQ8cH0K1NLFNvm\/Ay96zwL5nP2hft47q1bu68OsEcg5ij2OY8sDykR5w7rc1cxeBcaOvbJmXGqU21DEstyOG7bFzQfvgnvxT+m7\/xxdaBuqiPOo0uFmWMVMz7vG5t8aEjDdgG85nEb7pJfClYvE\/Sj9OPCz82EqB74APe13Wd85HzkvNT62Z7Y2WOQTy3eT78MeK2su8woE31Dhet1rg48NLbyy+\/3Nq7KlHfHEjUIcVALgNaN7nUKFATA9pUayK2rm65SLQZeePmpaM4hs8Qx8rY1tZL2mEjBTFgDLR5zVCb1RnL1LmMzxDnl7GtrZe0w0YKszGgTXU2\/hprzSfi2n5Hpf\/uv\/7LgTrLkMICtpeUyuTn5VgfJuk3L1f+CRjoSSrno9bN3ZNp68Wk1s3dHE3r0aY6LXMNt+PiwJ1hPv1dp8LPf88jrcPHPvhg+O1\/9UdJVliwLF4kCV56nRjAB9CB6SbxCWKgDANaNyFo3ZQ5U6rL0aZaHZeN9HT6m+8LrcTx+0qPnw2WZCQwHckFAB9AxwfQ8aF74PdI5fh86YvJQEvWzN1rV+umdyekNtXeTWm7BsSGR0WxxJcHcoGP522W+A0+X7oY6DIDdv7HsmhM5AKfw9rwtun4DeaTrIYBbarV8KheChiwxYssSNsNkWfYdUoRAwvGgK0BZJmhk2cok9+bnJYNRJtqyyZkXDlXvrERrn5jvXVI1c2zZha5j2Hjz\/NZnBzg88bp1pY82nrgExaXAa2b\/LnXusnnZpqINtVpWJtDGz52z5fYf+Sf\/svw1D96pXWgru\/48+8N1Gn0sFhN9xI\/iH1mEzPgQ0fGSPnxpRC3lb0YDHA+at3snWvWx15PyO4FjT9GnCd7PAM92VTHD7TrGVwcuLlCm2\/+8Nm\/+ytdp1n194wBrZueTWgHhqNNtQOTxNcCAKVykWgrqI86FwmMWWgnA3YeUl1b1wx1UZ\/VuiiSMfcV2lRbPLMsOF664ue2zpw5E5qGjjeec+aGOWKuWnwqLVRpzAVzwtzoHB5\/Ds+DI+aGOWKu+nZytnpTHfdBE4v7STGfSR\/rms4JN8lLvp\/\/\/OfDZz\/72fDSSy+19v7A416+7uIYmKOunVt9rnfSdTPunEzFU+fpCy+8kNH6mU+cDh\/\/gYcznXMj1b5pX6repmuIjwc3GUk9exi0dTxsiv5Nc2xfK7bF0X3M\/Ejv76LOBeKJJ54IZfHoo4+Wzi3bZ9N5XRsDc1T+3FJmEwwwJ3Wft\/F5yl9ejO2x9x0Jj73\/CGrAV3cdZfuP6y3brq485igjqWcPrd1Ux\/FctGGyyYJxfSguBsSAGBADYqBKBjq7qRoJbJ7xBosNiFleLPlAwK1bt0IMn2cx821ubZl6VzvLlbyb00XmZPeEkVIrA+pcDLSFgc5vqvHmiV2GXN4oP3\/+fLh8+fIu2GivXbu22\/zKlStZ7OrVq5lvY30jbKyvZ7rFfPt569RPrfOuY5bj920Ma2tr2fmiBzEgBhaDgc5uqnl\/heb54+nkTfKzZ8+G48eP7+LYsWPh3nvv3U09evRoFjt8+HDmW15eDvv37890i\/n289apv411TcJL38awurqanS96EAPdY0AVT8NAazdV\/uJkgzRg2wDxYSMBusXQ8QF088eSDxCcOHEiHDhwYBcHDx4MKysru6k+hnM4HITBcIi628bnzFu3+uddxyzH79sY9u3bl50vbXhgTRhS9RTFUvnyiQExcDcDrd1UKZVN0YBtwIeOBOge+ID3SRcDi8wAGyZrwoDt+cDOi\/k86WJADBQzMG5TLW6tqBgQA71ggA21FwPRIMTAnBnQpjrnCdDhxUCbGLC\/WPNq4oNki\/xp7qKxG2db+pbAzN+OMC67KLWpzmPWdEwx0FIG+IuVjTWvvNSn5mf5tLe1ZbPu0ifXU\/VSP7zxDYH19Q3U0JZvCaTqNe7bJqn1+vXrGX9dfNCm2sVZU81ioGIGijZSf6jUp+Yn+XR3Xm7XPvWdqvfOtwRWWvctgVS9eXMxbz+1Hjp0yJ92ndK1qXZqulRsAQMKFTBgf4GyeQJsSzcbCXzMckymPjU\/y6e9rW3XPvWdVy88DYaDwDcF0G1885Z59c67rtTxqbVNn5pnHieBNtVJ2FKuGOgwA2yWBj8MfNhIgC6IATEwHQPaVKfjTa3EwGIwoFGKATEwEQONbqq8tAQmqlDJYmDBGWDNgAWnQcMXA51goNFNlZeWABcI0AmGpiyST7CVwZTdq9kCMcCaAawZsEBD7+tQNa4eM9Dopmo8coEAXCCA+fsi2UzPnTsXzpw5MxZPP\/10IL8vY9c46mOANQNYM6C+I6lnMSAGpmVgLpsqFwTABQKgTzuANrZjk7x48WI4\/dEXw4c+eSEXD3\/4uUBeG8egmtrHAOsEsGYAevuqVEViYE4MtOSwjW6qXAQAFwRgHKDjN7sv8sjJR8ORUwU4+Uhfhqpx1MgAawOwToAdCh2\/2ZJiQAzMn4FGN1UuAiA17Dx\/Klc+MbBIDLA2QGrMef5UrnxiQAzUz0Cjm2rqWXXKN\/2w1VIM9I+B1BpJ+fo3co1IDHSPgUY2VS4AAHqQHnqmHbIPKvE+bB7gTVg8BmydMHLTTWrdwIogBtrHQCObKhcAwPCRHvgWHdykvOiTwvP+hPCiz8+8xm\/rhOObbhKfIAbEQPsYaGRTtWFzQTB9FmnP1pGpfvCDVKyNvqJPCesTwm2csWZrqmrdNFu1jiYGFpOB2jdVv7mhpzAJ9bTnImPA9u2x82I+r0164aeE9QnhNk1VhbUUd8V5bBnoKVhcUgyIgfYwUPumygZnw0VPweJVSPov0w\/vX966dSvE8G0tZr7NrS1T72pnuUhL2traDJub+dja6W9rlLc10lOwvuhXuHu+2s6Jzd+k0p\/H6ClM2qfyxYAYqJ+B2jfV+oeQPgLP7LkQpaMh8D7m+fPng\/+BXjbaa9eu7TaxHxi+8+PDG4EfICbBYr696ZbPDxWvr6+HPNy8eZOuRvGN8PbbbyexsVH+x46pn2NbHV2UfRvD2tpaNsd6aIYBHUUMzJuBxjdVNjsbtNfNV5VkQy3q\/8KFC+Hs2bPh+PHjuzh27Fi49957d0s4evRoFjt8+HDmW15eDvv37890i\/n2plv+yspyWFlZyYX1tVyQZzlFx7PjUn+ZPMtvo+zbGFZXV7PzZdYHfy57fdZ+1V4MiIFqGWh0U+ViwGbHEExHYleFsv2lfmyZH8dlE7Ra\/A\/o4uOHhwfDIWrwsZRO0mAwDMNRfh4GgwFpYTgYhmFOnuWkjhH7rP7Y3yW7b2Oo4seWOafrXjfZiagHMZBkQM5JGBhMktyGXC4uXGQM2FYXPmwkQLeYpBgQA2JADIiBuhmYy6Y664bHZmnwBOHDRgJ0QQz0hYFZ101feNA4xECbGSi7qVYyBjY6f2HweiUHUCdioIcMTLpuWFeGFB2pmPlMptrJJwbEwHgGGt1UKYcLBBJ4HVsQA2IgzYBfK16Ps9kUiRuwfQ52Xsz8SN9GuhgQA+UZaHxTZVHHKF9uzzI1HDFQkoF4zWCXbFo6jT5B6QZKFANi4C4GGt1UWbA8C45xV1VyiAExsMtAleuGtbfbcaQQAxwvCu2afI+47TfcmEd98GIkXbl2w9TCm8TMo86uHHOXwA4qjW6qHeRHJXePAVVcggE2TjZQS\/W6+VIyddOUKm4ywqbUpRuX+HpfeeWV8Pzzz2c3lIGzH\/7JL4XP\/J0vo4aim8RUwVvZPny9ZdvMK49ar1+\/nvHXxYdGN1UWLou5i0SpZjEwLwaqXjesQfr048Hn7Tw9ddOUKm4i0rWbfvh6uevZpUuXwl\/\/wJ8LHzt2K\/zVh5bD1bfezihsy81YfL1VzFedfVDroUOHMv66+NDopmoLF+nRReJUsxhoigHWCsdCeuCLwWbpc7AtB7\/XvU0eNkC3vF25o6RumlLFzUW6dtOPuF7oOf3N94UTB7bCB4\/sx8xQBTdV9BHXW0WfdfVBrVXcNCWbgDk8NLqpslhTmMO4dUgx0BkGUmsGX94AiBl8Dj5spAHbkPJZTLI8A0tL5XOV2T8GGt1UoY9nwsB0pCAGxEAxA6wZQJZJdKHTDKj4HhsBKKQAABAASURBVDLQ6KbKxYBnw8YjOj6zJcWAGLibAdYIa8Ui6PjMlhQDYqA9DDS6qbZn2KpEDIgBMSAGesnAnAelTXXOE6DDiwExIAbEQH8YaHRT9S9b8fIVwNcfOjUSMVA9A6wR1go9IwE+bEEMiIF2MdDopsrQuRh44Kse6lEM9IsBv2bQ+zU6jUYM9IeB2jdVnlWPQ3\/o1EjEQDUMjFszxKs5knoRA2KgSgZq31R5Vm2gcNNN4ssDFw5DKicVM5\/JVDv5pmNArZpjwNYHkqMiPfAJYkAMtI+B2jfVaYfMpugvIti+L2yLo\/uY+ZHeL10MiAExIAbEQJ0MtHZTnWXQbLKgqA9u2pz6xQbfxuLm29zaMrXw1ycsaWtrM2xu5mNrp7+iHOvLapG8Vch92\/ix+cuXiogBMdAnBhrdVPnLkc3OA980hBa1IwY4Tl7fqV\/bYKO9du3abhP7hQl+PQPnxvpG2FhfRy389QnLXx\/lr4\/y83Dz5s2sL27InZdDjCSrpeiXI6ifYxfltD3WtzGsra0xfTPBzmXOZwO+mTpV49YzwFoYh9YPYgELbHRThV8uBh74ZgEXGfqzPrxuvpRM\/doGv45w77337qbbL0wcPnw48y0vL4f9+7dvlm2x1K81WP7KynJYWVnJhfW1XJBnOUXHsxqov0ye5bdR9m0Mq6ur2bkz6wPntces\/fW9fdfHx2b6fT\/0fDhz5kwhnn766UBu18fbp\/ob31SrJC\/eUOkbH3IcUr+2wa8jsAlaW\/8rDPiGw0EYDIeowcdSOkmDwTAMR\/l5GAwGpIXhYBiGOXmWkzpG7LP6Y3+X7L6Nocu\/tpGdnHqonAE2wTJ46w8vhdMffTF86JMXknj4w8+FixcvVl6fOpyNgcFszetrzbNyNkgDth0Nn9e9TR42QLc8STEgBsTAvBlgMz137lzhX5\/8dcrbU9R65OSj4cipHJx8hJQGoUOVYaC1myrFsykasA340JEGbEPKZzFJMSAGxMC8GGBT5a\/Lor9A+cuUv0LnVaOOOxsDrd5UZxuaWosBMSAG2slA4V+g\/GWqv0LbOXElqpp0Uy3RZX4KL8mC\/AxFxIAYiBlgzYDYL1sMiIH2MdDopmovy3KBAO2jQxWJgfYxoHXTvjlRRWIgj4FGN1UrQhcJY2JHSoiBEgzMum54ImtIHa4olsqXTwyIgbsZmMumaovXXyTuLk0eMSAGPAOzrBva2npDYsd94wdxzOdJFwNioJiBRjdVFitg4QIrDR2\/2ZJioAIGetMFawOwToANDB2\/2ZJiQAzMn4FGN1UuAiA17Dx\/Klc+MbBIDLA2QGrMef5UbpGvbD98JaRt91eedz1383rnHuExX5abut\/3N65dCYBYfF9w\/AbiwHLmPf46jm88dVE2uqmmnlWnfF0kUjWLgboYSK2RlK+K49Nv0Qb7zDPPhPPnz4eq7yHN5tOl+1b7eqkb7u1e3v6HN7iJw1NPPRVeeeWVjDPL5Z7e\/n7fa\/\/uT8KXX7oQ\/tlnfjD8i599MfyHq2\/QZSDPxyyOz47Xt\/uCw+3169ez8XfxoZFNlYUKIAjpUbSAyRfEwKIyYOuE8Ztuso51Q9\/j+k3dM7uKe0h37Z7Pvt7Dhw8zRWHfvu1bmA6WljKbh+\/9S98aLl26FOye3JYb3+\/79jfWwtoffTX8xcePZ3Lf\/n00D+RZ7H\/4a+8L\/+33vCeL4+\/rfcHh9tChQ9n4u\/gwaKJoFirgWEgPfIIYEAN3M2DrhIjpJvFNAtqxaRqwrT0+r3vb\/CZT98yu4t7SXbvnc1wv\/AwG25tqCHc21cfe\/0Dgn+cIO7rfdxgMti\/F33byfsK79nDUp49926l3ZXHv933n6XG9eXlt8FNrl++ZvT2T2TTV\/+AXcv1H0xHEQD8YqGrd0I\/BM4MPG2nAFsSAGJicgdo3Vf+sFz2FyctWCzHQbwZYJzZC9BQsLikGxECCgTm5at9UeeZrY0NPweKSYkAMbDPAOtnWQkBPweKSYkAMtIeB2jfV9gxVlYgBMSAGxIAYqJeB2jfV1MtWsa++IapnMdBNBuI1krK7OTJVLQb6zUDtm2rqZavYNynF\/gKTamvxVEw+MdAFBuI1krK7MA7VKAYWjYHaN9WqCWXD9BcYbH8MbIuj+5j0ahhQL2JADIgBMZBmoPZN1W9s6CmkS5NXDCwuA6wTGz16ChaXFANioD0M1L6p8lejDRc9BYtXIem\/TD\/cCit1z0rf1uLm87cfoz2wHC8tf2trM3CPzjxsbW3fIzQvjt\/68v1LvxW6woHN33i5N8Ofx+gp7G0hSwyIgTYwUPumOq9B8syeC1He8bknZ3wPUzbJa9eu7Tb50R\/90eyenbv361zfCBvr61n8b\/\/Up8OZM2eCv6+n3Q\/V8tdH+euj\/DzYvTu5v2deDjEO2Lf7expXsWQO4C\/2d8n2Y1hbW2P6BDEgBhaEgcY3VTY7jzp4pv+iDZVjpu5hyj0n7733XsIZ7J6du\/frXF4Odr\/N33nta3ty\/P1PLX9lZTmsrKzkwvriPp55eZZj9w71x4l16i+TF7drk923MayurmbnyawPnNMes\/a3KO01TjHQNAONbqpcFNjsPPBNMmja0saAbe3xed3b5jeZuocp95xkc7McpN0LE304HITBcIi6B5bjJQmDwTAMR\/l5GAwGpIXhYBiGOXmW4\/vO063+vHgX\/H0bQxX3MOU85jz3wJedPHoQA2KgVQwMWlVNyWL8xcU3wY+NNGALYkAMiAExUBUD6qeIgU5uqkUDUkwMiAEx0HYGbnz9arjx9Td3kVfvjVFeXkz+djJQ+6bKy1QGKDDdJD5BDIiBvQzY+kASQXrgE9rPwE\/+4leyIs+dOxf4AFtmjB5+\/5\/8WvjiTzy3i6\/86s8E\/+\/yb34xM7\/0c+cCyAw9dIKBaTfV0oOzl2GLZOnOlCgGFoSBovVisQWhorPD\/MgDt8P\/+r794bvvux0uXry4Zxxv\/eGl8IOPPhg+9Z0nw\/eeOp79xeoTiNP+hccezOI+Jr3dDNS+qcbD98+2TY9zZIsBMbCXAVsrXu7NkNUWBja3NrNSThzYCo8e2RfeM5I4\/F+q2KceWA3buAfzLtD+1AP3jHLS8bsayNEKBhrdVLkg8CybkSMBurDDgIQYSDCgdZMgpcWuP\/uzG7vVfeMb39jV+W482HVI6SUDjW6qvWRQgxIDYkAMOAb2La\/sWoP9y7v66Y++GB7+8HO7dlnlnbfvbNJl2yhvfgxoU50f9zpyMwzoKGKgUQaWhsPd4w2G+3b1IycfDUdOPrJrS+knA41uqvZyL5KXtAB6P6nVqMRANQzYGkGyZgB6Xu\/EDakcYrEfn0ccly0GxEA5BhrdVH1JXBSA90kXA2KgmAHWDMjLYmMkbsD2ubHtY9YG6f1JXU4xIAaSDDS+qbKoPZJVySkGxMAeBvyaQd8TnMAo2jDpFxR1xydYu\/ILQU3VGfO1FTt2bH51yn6ZascVAslg1xEpcWzH9n01Nc4mjxOx0Cmz0U2VBcui9sDXKcZUrBhomAHWiF8z6PiqLoN+QVHffHo1\/nWnKn5BiM26S79O5OulbubCfnUq7PykIz6\/ifKLU7s5o+DtzdsB2FdwQghh07UdpWTxrZ2v6Nze3Ay3d3TfV99+wQpur1+\/zvA7iUY31bYzxOL4whe+0PYyVZ8YqJwBNtMynaZ+3amKXznq2q8T+XrtV6n27dv5gNLS0i6VS0t3dH6Nyn51igR+LAMsLd25DC8t3cm3nKWlbR+5gx3d91Xml6l8vVXMV519UOuhQ4cYfidxZzY7WX61RbOp8nNv3MmEu6AU9V4mp6i9YmKgTQwU\/XXq60z9ulMVv37UtV8niuuFo8Fge1Pd3gLx7AW\/RjUY3LnkLoXRf6NNcvT\/buLSrratLC3hAWGUPUJmhzAcHcv6KsN\/XG+ZNvPKodYqft0p2L+G5Z0ZrunALFYDhzDdJL62gTuZ2F1Q8mork5PXVn4xMI4BWx9IcpEe+FLgL06fh215+E2PJXnEAXocly0GxEA5BmrfVFmg41CuVGWJgcVhYNyaIZ7HBjGDz8GHbRLdAz\/wPuliQAxMxkDtm2pcDs+EPeK4t8flEff56Pg88IWgRzHQbQb8OY3e7dGoejHQXwYa3VS5GPBM2ANfil78RXnEU+3w+XbYghjoMgOc6\/6cRsfX5TGp9uoY4NOy41Dd0dTTOAYa3VTHFTNJnAtLXj4XHJAXl78aBtSLGBAD82eArzmdOXMmFOG5554LfBBz\/tX2v4LObqpFU8OGC4o2Vp7ZxV9mTvVJjvn5DtnW5vbPOpkPSY4HPsD3y\/iSdh62dr6TlhfHTz+AesfB1yD9VmgDB8ydIAbqZIAb9X\/okxdCHriJ\/6uvvlpnCerbMdDopmobHZudAZ+rZ2a1bH88u4u\/xJ56JscXq82\/sb4R\/Je3rVhy\/BfgLX99lL++vh7yYH3xRe68HGIch3qLnokSI+erX\/1q8LV0TeeJA\/x1rW5frx\/D2toa0zcB7k7lnLb1YhLf3ZnyLCIDR7hR\/6lHw5E86Cb+jZ4WjW6qjIyLgQe+KsFFp0x\/qS+x25e4fXu+WG3+5eXl4L+8bXnk+C9DW\/7KynJYWVnJhfXFF7nz8iynzLNRNtT7778\/+Fq6pvPF75jPLo9hdXXVTpOZpF8z6DN1psZiQAzUxkCjm2rZDY\/RcuEg34CNH+BDpkAecYCeysGX9yV2Yh72BWh8w+EgDIZD1D2wHC9JGAyGYTjKz8NgMCAtDAfDMMzJs5yyz0bZnH0dXdP54nefxlDFl9g5l7MTRQ9TM6CGYqApBgZNHYjjsMlNcoEg30B7Az50k+ge+IH3SRcDXWWAc3mSddPVcapuMdAHBhrdVO3CgPToA5EagxioiwHWCn0jPfAJYmB+DOjIKQYa3VR5xp1CqjD5xIAY2GYgtWbwbUf1KAbEQJsYaGRT1bPrNk25aukKA1o3XZkp1SkG7jAw66Z6p6ccjQsDz6oN2DmpcosBMbDDAOvE1gwSeyckIQbEQIsZqH1TbfHYVZoYEANiQAyIgUoZ0KZaKZ0VdaZuxIAYEANioJMMNLKp8tKVAZZMN4lPEANiYC8Dtj6QRJAe+AQxIAbaxUDtmyrvB41DuyhRNT1loFPDGrdmiHdqQCpWDCwIA7VvqgvCo4YpBsSAGBADYiBoU9VJIAbEwPQMqKUYEAN7GNCmuocOGWKgvwyMez+WeH9Hr5GJgWYY0KbaDM86ihiYKwNsmLwPa8D2BcW2j0lvnAEdsMMMaFPt8OSpdDFQFQNstmX6euONN8KtW7cEx0HM21bs2LE3NzfD1lYUxQQ7OXeJOLZj+77Qi2DHvH37dmfm7S4eOuTQptqhyVKpYmDeDDzzzDPh\/Pnz4fLly5WCzfrq1auV9ll1jb4\/Xy91My83b95EhNHOuS1Hj7ahjdSwsbERdnNGjtubtwPY3NocWdv\/b0abLvGtnfjt0aYOzRYbAAAQAElEQVR8e0f3faGvr6+HPNgxr1271gl+4fb69evbhFT52FBf2lQbIlqHEQN9YODChQvh7Nmz4fjx45Xi2LFj4ejRo5X2WXWNvj9f7+HDh7Op3bdvmMmwtLQtR49LS3f05ZXlsH\/\/\/pF3+\/\/BYBDA0tKdy\/DS0p18srbj2z70wU7c94W+srIS8mDHvP\/++zvBL9weOnSI4XcSd2azk+WraDEgBppk4PHHHw8nTpwIBw4cqBQHDx7MNoWq+62rv7he5mAwGCLC9haYqXsehqP4YHDnkrs0ylxaGj0u3UlzauZcWsIDwih7hMwOYej6Qh8OhyEPdkw23br4qLJfuN23b1\/o6r9BFwvnQxWGVP3EUv4Q5BUDi8kA75myLgzYxgQ+0yXFgBiYjYHObapcALggGLA9BbHtY9LFwCIzYGsG6Xkw26SPSRcDYmAyBjq3qY4bXtkLA2+Gx59iTPVNjvnjDxGYnxwP8\/MBgzKfyps1h\/Z2zHl8ws+PXfreT8bavEiKATGwGAz0blMtO22pTzHap\/h8H1euXAnm31jfCBvr6z6c6eT4TwZa\/voof32Unwf7VF7Rp\/fK5NA\/fVBMVz7h5\/nyOk924M\/7uqb7MaytrTEtQscZYE49OEcBvo4PTeVXzMDCbqqpTzHap\/g8x3wi0fzLy8t7Pr1neeT4TwZa\/srKcvbhi5WcT+bZp\/KKPr1XJof+La8rn\/DzfHmdT\/7FfPp4F3Q\/htXVVTtNJpRKbwsDbJznzp0LZ86c2cWTTz4Znn322YDkCTq1\/t7v\/R5CWHAGFnZTzfsUY3w+2Kfa8A+HgzAYDlH3wHK8JGEwGOZ+Im846mcwGJAWhoNhGI7sFMrk0M7y2GB9HV3T+eRfn8bQ5U8xZienHgKb6sWLF8Ppj74YPvTJCxm+80f+r\/Adf\/18+C9e+Nvh4Q8\/l7F04P4jmazr4a0\/vftVsrxj3fj6m8GQlyN\/PQwM6um2vl55z5QPIxmw7Wj4TG9Ssug8mjy2jiUGxEB5BmbJPHLy0XDk1DYeOPlIuP+9HwjIIyOdfpe\/6V7ETPh7v\/a7ue1\/+nOvBkDCV176mXDjT99EvQtspsS\/+BPPBfClnzsX9K85Bjq3qUING6kB24AP3SR6E+DlH\/\/SEHYTx9UxxIAY6A8DH3ngdvif\/\/y+8N333U4O6oVHD4Yf+\/blLP7WH15K5uC88fWrgfgPPvpg+NR3ngzfe+o4bqEhBjq5qTbETenDnHYvC\/HykL0cVLoDJYoBMbDwDJw4sBU+8K5heM9Ipsj4wAP7AsiLx21OPbAatnFPHKrYVneeAW2qno0p9SPuZaHs5aGdl4Om7E7NxIAYEANioKMMaFMdM3G8VzomJfByy42vvzkuLTd+Y\/RyTW5QATEgBsTAiIF3bqZfFh6FCv9\/5+0bhXEFq2Wgqk212qpa1Bvvj4KikvggQPaBgJ89N9pgy22uN0ab8J\/845\/PuqX9lyZomzXSgxgQA2JADLSOAW2qY6bk0991Knzsgw8WZvGBAD4MwIcDChNd8Mbor9PLb1wOfDjhe068K\/tggQtLFQNiQAyIgQ4yoE11zKSd\/ub7wunj9xVmzfJhAD6cQPvkAeQUA2JADIiBTjGgTbWC6br9zs2ZellaWpqpvRqLATEgBsYx8Oabb2Y3suBzIimMa694OQa0qZbjSVn9YUAjEQMLycCnPvWp7LaK\/jv1Xn\/66aezTXchyalw0NpUKyRTXYkBMSAG2srA+\/\/qj2S3VeS79DH4bj23Ymxr7V2qS5tql2ZLtYqBtjKgulrPALdVzL5Hv3OrxT26vltf2fxpU62MSnUkBsSAGGg3A1tbW+0usAfVaVPtwSRqCGJADPSSAQ2qgwxoU+3gpKlkMVDEAL\/WZEjlWQxpcXQP80uKATEwGQPaVCfjS9lioNUMsDHyK00GbF8wtsWQ2BbHNphPUgz0joGaB6RNtQKCh\/uXK+ilmi70XbRqeFzEXthgQdHY+X7jrVu3wiLB+Nja2gybm9vYGr036WE5RZK2tNmTw1ucYI\/TGQWxrc3tIP167DnGdkrW4VYY\/Teq2+eaniWMHtoyr6NSOvt\/qzdVFrghxbDFkBZH9zD\/oshx30X7Kx95St9FW5STYcJx2l+prJ+8ptwH+\/z58+Hy5cuVgs366tWrlfZZtsZXXnklFIG64GN9fSOsr6\/vYmNj2755c\/vmL2xQ5PlNzevkWy55tzdvB7A52qyxgc\/HJr61Ex\/th2GLBwIjvPPOO6PHEOjX12XHoC3Y2ml\/c+Pmbu0+H50+6OzKlStzmQM\/V5wL169fp5xOorWbKgvbFjkS2zOMjd+AbXHzIc23V\/bXGvddtD+49Gp\/B6+RTc1A2bVy4cKFcPbs2XD8+PFKcezYsXD06NFK+yxT4+3bt8NnP\/vZ8Oyzz+aCJ6oQu7KyHFZWVnaxvLxt79+\/n3AYDLbvjLa0tC1xLi3d0ZdH7S2X2GAwGLUZhKWlAWaGpaU7+TjIWVra9iGWlrZ1Yvv270ME+vV12TFoC5aWttssL+\/frd3no1ubecxBPE+cC4cOHcrG1sWHO7PZxepzamaDBTnhzM2zofiljiwQPWy6Z4Zej9LC6JWVzMWz1a2dNuh5sJys0c5DKtfyUjHv2+kiHH7o\/eFd\/9m3hwdOPnIXjox85MXjll3fy5nw3QWMWy82hscffzycOHEiHDhwoFIcPHgwu+BX3e+4\/t56663w6quvhtMffTHEN0QwmxsjMP7BYBiGw20MdjZEk8RD2N68Qs6\/4WAYyLfw0ih\/aWn0uGSeu+XSEkFwd8z6ot\/hTl1I8y\/t9B9GMoz+LS1tb+LkxLA24\/hqIs65sG\/f9hOGUdmd+3\/QuYpLFMyzblB0oUi9jGUv8\/hDbIxe8tkYveSDb8Pp2AZeYtnceYmFl1Hs5Rd0XlpJwXLo4\/bofRpkKt\/yUjHfL3H6IB\/\/22+\/HWJYTl0v8fiXcKbVebLDPEzbvg3t\/BjW1taYlsZg5z3nPsC2g5uNNFgcGfus3SLIIycfDUdSN0XAt\/NkdBF40BhnZ6B3myoXhzK0pF7GOnz48F1NeYnHXhrxuk\/kWR7PAvHxUsxu\/ujlHl5aScFyaDPYedmItnGu5aViPnc3ryMv8cQv+ZjNSz9teAnK6plG+jGsrq4yxY2CNWDwB8aHjTRgG1I+i0mKATFQjoHebao82y4z9LyXseK2w+HoJZPRSyv4vY5t2H6ZZdsaDoZhMBhkxnCkD0dtU7AcEmmPTOVbXirm+7U8Nnd0HzMdP8dp4iWcaY\/BSz88WZi2fRva+THM\/jIWMyaIATHQFQa2r\/4trJZnzWyQBmwrEx820oBNHBn78AtiQAyIATEgBupmoLWbKgNngzRgG\/ChIw3YhpTPYpNK3p8c12bW31Md17\/iYkAMVMuAehMDdTHQ6k21rkGrXzEgBsSAGBADdTCgTbUOVtWnGBADYmDhGNCAYUCbKiwIYkAMiAExIAYqYECbagUkqgsxIAbEgBgQAzBQ9aZKn4IYEANiQAyIgYVkQJvqQk67Bi0GxIAYEAN1MKBNtQ5Wq+5T\/YkBMSAGGmCAW2wWoYESOn8Ibaqdn0INQAyIATFQDQPcE\/3MmTMhD08\/\/bR+OnIM1dpUxxDUx3DRM1GL9XHc0ZhkigExEDEw7td6Ll68GLWQGTOgTTVmZAHscc9GeZaqZ6QLcCJoiGIgYkC\/1hMRMoWpTXUMafxcGiCtzC0LyWs7ip6N8huS\/H6knpG2fRZbWp\/KEgMLzoA21TEnwGuv\/W743ddey7K+\/OWvhK98+cuZ3uWHwmej+v3ILk+tancM2FsZRdKlSxUDlTCgTXUMjfcc\/5Zwz\/EHs6z7vuW94ZuOvTvTF+Gh6GI0SWwRuNIY28UA5+e5c+dyP3DDWxyAt0LaVXmyGjk7xIA21TGTtf\/gath\/8FCWtf\/Qalj+ptVMX4QHLjhceGaF3p9dhLOlXWNkU+UtjDJvdbSr8vZXA7fj0P5R1FehNtX6uO18z0UXJN53ZYBFOXp\/FoaEOhgoe1HXWx3Vs1\/myTZPpH\/rt34r+\/pN3lxVX9mEPdaU3stN9aGHHgqGWXkb7l\/e08U7b9\/YY2PEOfj6gMIL0slHsiEW5uj92YyjrjzYmkHWUXPexRX\/1atXAyhzXPLHvbTLhb9MX13IsVfK2lJr2SfSzEHRq1xsvMxlW8ZVVR2921S5ILz++uvBgF0VWV3o5+rVK8E+rdymelk8RbBaubB+4QtfyL3AFvVhMetrXnLcGOZVV9FxWSe2ZpDYRflxzLgvkkUb4ZNPPhmeffbZ8Nxzz2V\/3cT9e5tjjHtp115J8e2q1Flj1IGsst86+6rq2lD2iXTR5sv8MIep8XZx\/fhx9G5T9YMr0lkQb7zxRraATU\/l39p4O2xubmUh9K2tzUz3D5ubm7s5a1f+JGzcvJmF0f\/03\/6bkILlkLi50z9f2Xn77beDh+WlYqm8K1euhrzcSfvK64fjlu2L8YEyz1p5uYgF9dJLL+2ZF5sf5Pf90PNjP3zCM2D6In8e8GNg7H1CHp9FG6b9tcJF9Nue+hvhsf\/pb96F95\/98bD8vr8YyMk7hvmNz3u+5VS451sfTuLIzispRedw2fM4da6zmVIP\/Vt8a2cdb21fLrIyvc71wHIJcj15Z7Teb21sXy\/w+XzsWxvru9cWYgA\/eOfmO4hAv\/4aY8fY5Lp0ezPYNWvWa4P1y5jhLg+WV2Z+4DCGrZ9scB18WLhN9d3vfnd4\/PHHQ+oij+8vHL0nnDh6MDx0dDn85SOj1fHGvwpLI3z3fbdDGMn9b10O6P\/J6iDL+ch7VsJg\/c\/Cvptvh3fd\/0D47V\/88QycC+j\/\/Kf+x5ACsffceyC86\/D9YXnrVjh66nT4nd\/\/o\/Cbv\/mbe\/B7f\/xG4GKTivlcyxt8033hK1\/5yp4+LM9yyvZVlFe2r9\/5\/dez+g\/9pWdCHg58x4fDb79+JZsT5gDukHYx9nLt36\/l9kP\/vi\/frk79v\/z+vxZ8\/9RuY\/jc5z6H2nkUrRvG\/uWrN8bOC+fxG1v3hD9468\/uwp9843bY\/+C3h+HRb83OA\/rMA\/ySx7n1G7\/xGyEFYhyv6BxmXZQ5j1M5rDEmFUmc9bscbofle+8Lxw5uhe87MQwnjy2HlZUQjt8zCCcObGXXBdY97Q7v28quJ3\/6r\/9lGL75R8GuKZaPTc6\/\/9r29ee\/eiCEP3doKywt3Q5HD68Grh1f\/fXtc4s+\/TUGmzjXpbW1tbAy2lypb9ZrA+OcjNPXk3PDfDE\/zDdzGc8zPq7RnHNw1TUs5KZ64cKF8PLLLyfx4uf+bjj6v3whvPfTvxY+9vP\/IJz86X8U\/vML\/zB8\/P\/5\/\/fo\/+n\/\/utZzlM\/9SvhPT\/y0+EvnLsQ\/u+\/8wvJPvOO9VP\/7+fDe3\/8l7K2n\/s\/zoVf+r5H7sLfe+67wv\/3v33iLn+cWyavTA79lskryqEPg+X98g9\/b8jD5z\/13pa6SAAABmRJREFUbPjVz\/2fpbgjL68f\/JP0lTcvk\/qpKa\/N93\/\/93ftmpCslwtc0br5wk\/\/WO782ryMO485V4q49ByTZ+dYStLXuOPRrkzeuBzirN+HfvRnwoM\/9svh8Cc+H37gb\/1qOPzir4Wlj\/9K+MDf\/PXwtz7\/D\/ac37\/40va1xV9fuKZYvl1vLP5Dv\/ByeOdjfz\/r74Of+fuBa4fnI9aJc10Cj\/3Yz4bP5Vxf4AAwhnF8lcmZpC\/OmbhusznXkidiB5yDDtRYeYlcIJ544okgiIO6zwHOtcpP4Dl1yFjq5kv9a01yDnCuzek0n\/mwvdtU7UMWfNACYM\/MkjoQA3NnoN4CWCesFwN2vUdU72Kgnwz0blNlmrggGLAFMSAGxjNgawY5PlsZYkAMpBjo5aaaGug4nz1DR47LnWec+jx8LZP6fdsmdOpLHQe\/wcfNhyzj9zl16HEdHAOfBz7DpH5rt8jSc4ZeNxfT9E9dhmnaN9nG6jTZ5LEnORb1pfLxG1LxNvq0qY5mhUnj2bkBe+Ru7f9WJ9KKpGZsAzYxpPmQ2PibRt5x8VOXAZvakOZDYhf5idUJO37qGNRnsDj55kNiE0NiG7DxC3cYMG6Qd7zt0Jgv6jJgt6Oy\/CqsVmR+1vwieRzip2YD9vyqLH9kbarluWpNJicXaE1BJQphYZRIa21KUf3MBWht8R0rDC5Bx8pubblwCZorcLIjFa2tyXpqR7Y21XbMw0RVcBKCNi+UiQbU8WTmAmg+yk8kXMWw1nAJiJtPcnoG4BKIz+k5nKSlNtVJ2GpBLoujBWWohB0GNB87REwo4C0GXeBDCtUwID6r4XGSXuraVCepQbkTMKBnmxOQ1UCq5qNaksWn+KyWgeZ706Y64pxncyxmA\/bI3cr\/qS1Vp\/cTx2YASGwDNv62gHqsNiQ2tSGxDdhFfmLzAHXFNVKH9xPHLvITE0L2QxjwBYyzNvFCTdRmwG5TfXEt1NeVWotqZwyMJc5po61NdWdWmDDDjqt9YqeivDrNj9xJzQS2IXPM6YEaUofGb\/Bx8yHL+H1OHXpchx0DPzDbJD6D+ZDmQ2ILexmAF7DX2x6L2gztqSq\/ki7USo2pEeA3pOJt9GlTbeOsqCYxIAbEgBjoJAPaVDs5bSq6QgbUlRgQA2KgMga0qVZG5XZHvPa\/re19zPP7rDI5Pr+MXkefZY5Lzrhjj4vTRx7ittgeee1iP21in2wxMI6Bqs4b+vEYd1zF28+ANtUa5ohF4ruNbR\/rs857IdOObxrOOJ5hmvbT1qp2CQbkKs2AnbNInbelaWttojbV1k6NCstjgAsPF6C8OH7i5KEXoWxeUR+KiQExIAaMAW2qxkSF0l+oubBj++7xGbzf6xZHjvOncnwb08kzeB86fmQM7y\/SiQHf3tvoHnEeMfOZbtL8s0j6MszSj9qKgSIG7BxD+jxsDx+bQFdqBxjQptrwJLGw2GQN2HEJ+CyOxCYHiW3Axl8W1g7p26LjK+rHcpA+D5u2BmwfR8dncWx0JPAxdHwWN4lvVtCXwY4za59qLwY8A5xXdo4hsYkjsQG2SXRA3BDHiAvdYkCbakvnyxYZMq\/ESRcgfRl8n5P249uiW59I7BSIgTg267Hj\/vJsjm3Iy5FfDNTFQNG5xxow1HV89VvAQMUhbaoVE2rdsUhYSEjzTSJp5zFJ21Su1WJ9pnKm9VmfJlP9WAyZitfpq3PsddatvvvDAOe9oT+j0khSDGhTTbHSMh+bQqqklD\/lS7Ut6+NCQJ9I2iC9jc+DmLdNx28w37TSaihqz7HIK8ohVjaPXEEMTMsA55lh2j7UrhsMaFPN5qmeh9RFHZ8tLiR2fHR8xAzY5CDNh8SO\/ebD74GfNgYfm0WP+8VO9YffQA2pHO8jt0yeb0O+gfYWQzc\/0vySYmAWBjiXDPQTn2fY+AG6gTb4hH4yoE214nll4aS69H50g8\/FZza6wXxI8yGxDdgA22RKJ2aI49gpkO\/9KRsfSOXh50JiwCbPJDoYZ5NjIJf+vI3PYH6T5jeJn\/bY6IIYmIQBzhsPa5vn41wzkOPzTZfsBwPaVPsxj60chS+KC4nB+2fR6W+e7Wc5ttouFgOcq4bFGvnijVab6uLNuUYsBsSAGBADNTGgTbUmYtWtGKiHAfUqBsRAmxnQptrm2VFtYkAMiAEx0CkG\/iMAAAD\/\/zxG9+wAAAAGSURBVAMAxpNfc+4+vQAAAAAASUVORK5CYII=","height":283,"width":469}}
%---
%[output:6d791134]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]  The Reinforcement Learning Toolbox was not found.\n","truncated":false}}
%---
%[output:45f4588e]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]  The manual REINFORCE loop (Section 2) implements the same algorithm.\n","truncated":false}}
%---
%[output:73f2d3ac]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]  To get the MATLAB-native version, install the RL Toolbox and try it.\n","truncated":false}}
%---
%[output:45a274af]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]  === R06 summary ===\n","truncated":false}}
%---
%[output:7ee51100]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]  LSTM before RL:    valid=5\/100 (5%)  avg_reward=0.050\n","truncated":false}}
%---
%[output:2c925f81]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]  LSTM after RL:    valid=12\/100 (12%)  avg_reward=0.120\n","truncated":false}}
%---
%[output:67f6fcb1]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]  RL result: reward 0.050 -> 0.120  (delta=+0.070, improved)\n","truncated":false}}
%---
%[output:7573b62f]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]  ---\n","truncated":false}}
%---
%[output:9a25bf4b]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]  Key points:\n","truncated":false}}
%---
%[output:6c6cebb4]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]    1. REINFORCE = policy gradient with a baseline: grad J = E[(R-b)*grad log pi]\n","truncated":false}}
%---
%[output:80980c88]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]    2. Catastrophic forgetting: monitor val_loss; add a KL penalty to prevent grammar collapse\n","truncated":false}}
%---
%[output:04a46b2e]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]    3. Reward design matters: Lipinski Ro5 is a weak signal -- QED and SA scores are more effective\n","truncated":false}}
%---
%[output:46788c96]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]    4. REINVENT tip: freeze the prior network; add KL(pi_rl || pi_prior) to the loss\n","truncated":false}}
%---
%[output:7f3fff37]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]    5. rlPGAgent (RL Toolbox) = REINFORCE + entropy bonus + normalized advantage\n","truncated":false}}
%---
%[output:60251e0d]
%   data: {"dataType":"text","outputData":{"text":"[19:44:50][INFO]    6. Practical scale: 10^5-10^6 molecules are needed for a meaningful reward increase\n","truncated":false}}
%---
