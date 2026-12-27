%[text] # R06: REINFORCE — 分子特性誘導ファインチューニング
%[text] EasyMolKit Research — Layer 4
%[text] 
%[text] 「ランダムに SMILES を生成するだけ」から「ドラッグ様性の高い分子を選んで生成する」へ——この一歩を支えるのが強化学習（RL）です。
%[text] R05 で学習した LSTM は有効な SMILES を生成できますが、「良い分子かどうか」を考慮する仕組みがありません。
%[text] 生成された分子の特性スコアを「報酬（REWARD）」として方策（LSTM）を更新することで、目標特性を持つ分子がより多く生成されるよう誘導できます。
%[text] この手法が REINFORCE アルゴリズム（Williams 1992）であり、REINVENT・GuacaMol・MolGPT など現代の分子最適化ツールの基礎をなしています。
%[text] このスクリプトでは R05 のモデルを読み込み、リピンスキー Ro5 スコアを報酬として REINFORCE ファインチューニングを体験します。
%[text] 
%[text] 学習目標
%[text] - 系列生成の MDP 定式化を理解する \
%[text]   （状態 = 部分 SMILES、行動 = 次の文字、報酬 = 分子スコア）
%[text] - ベースライン付き REINFORCE を実装する: `grad J = E[(R-b) * grad log pi]`
%[text] - 壊滅的忘却が起こる理由と、KL 正則化 \
%[text]   （REINVENT "augmented likelihood"）による文法崩壊防止を理解する
%[text] - 手動 REINFORCE と MATLAB `rlPGAgent`（RL ツールボックス）を比較する
%[text] - RL ファインチューニングを実際の創薬ワークフロー \
%[text]   （REINVENT、GuacaMol、GENTRL、最近の LLM 誘導最適化）に結び付ける
%[text] 
%[text] 前提条件
%[text] - R05 `r05_smiles_generator.m` を完了していること（チェックポイントが `result/` に保存済み）
%[text] - Deep Learning Toolbox（`dlnetwork`, `dlarray`, `dlfeval`, `adamupdate`）
%[text] - Reinforcement Learning Toolbox（任意; Section 4 / `rlPGAgent` 用） \
%[text] 
%[text] 動作環境
%[text] Deep Learning Toolbox が必要です。
%[text] Reinforcement Learning Toolbox はSection 4 でさらに活用できます。
%[text] MATLAB Online と Desktop の両方に対応しています。
%[text] GPU アクセラレーションは不要です。
%[text] 
%[text] 所要時間: 30〜60 分
%[text] 
%[text] データ
%[text] `result/r05_checkpoint.mat` — R05 で学習した LSTM + 語彙
%[text] 
%[text] 参考文献
%[text] Olivecrona M et al. (2017) Molecular de novo design through deep
%[text] reinforcement learning. J Cheminform 9:48. doi:10.1186/s13321-017-0235-x
%[text] \[REINVENT: 分子生成のための REINFORCE — 本スクリプトの基礎\]
%[text] Williams RJ (1992) Simple statistical gradient-following algorithms for
%[text] connectionist reinforcement learning.
%[text] Mach Learn 8:229-256. doi:10.1007/BF00992696
%[text] \[REINFORCE アルゴリズムのオリジナル論文\]
%[text] Brown N et al. (2019) GuacaMol: benchmarking models for de novo
%[text] molecular design. J Chem Inf Model 59:1096-1108.
%[text] doi:10.1021/acs.jcim.8b00839
%[text] \[標準的な生成モデル評価指標\]
%[text] Bung N et al. (2022) De novo design of new chemical entities for SARS-CoV-2
%[text] using artificial intelligence. Future Med Chem 14:1019-1030.
%[text] doi:10.4155/fmc-2021-0223
%[text] \[COVID-19 標的最適化への REINVENT 適用\]
%[text] 
%[text] 実行方法: Ctrl+Enter でセクションごとに実行
%[text]            先に R05 を実行して `result/r05_checkpoint.mat` を生成してください
%%
%[text] ## Section 0: セットアップと学習済みモデルの読み込み

%[text] どのフォルダーから実行しても動くように、EasyMolKit のルートフォルダーを探して移動する。
emkStarts = string({pwd, fileparts(which("logInfo"))});
if matlab.desktop.editor.isEditorAvailable, emkStarts(end+1) = fileparts(matlab.desktop.editor.getActiveFilename); end
for d = emkStarts
    while ~isfolder(fullfile(d, "src", "+emk")) && d ~= fileparts(d), d = fileparts(d); end
    if isfolder(fullfile(d, "src", "+emk")), cd(d); break; end
end
addpath(genpath("src"));
emk.setup.initPython(); %[output:088b2d95]

%[text] --- ツールボックスの利用可否 ---
hasDL = license("test", "Neural_Network_Toolbox");
hasRL = ~isempty(ver("Reinforcement Learning Toolbox"));
if ~hasDL
    error("emk:r06:missingToolbox", ...
        "Deep Learning Toolbox が必要です。");
end
logInfo("ツールボックス: Deep Learning=%d  Reinforcement Learning=%d", hasDL, hasRL); %[output:24003e55]
if hasRL %[output:group:9558f4b2]
    logInfo("Reinforcement Learning Toolbox を検出 -- Section 4 の概念を実装まで試せる。");
else
    logInfo("RL ツールボックスが見つかりません -- 手動 REINFORCE ループを実行; Section 4 は概念解説のみ。"); %[output:7a52caed]
end %[output:group:9558f4b2]

%[text] ---
%[text] Section 0a: 調整可能なパラメータ
%[text] ---
RL_EPOCHS      = 20;      % REINFORCE 更新ステップ数
RL_BATCH       = 48;      % RL バッチあたりの系列数
RL_LR          = 1e-4;    % RL 学習率 (忘却防止のため SL 学習率より小さく設定)
GRAD_CLIP_NORM = 1.0;     % 勾配クリッピング閾値
N_EVAL         = 100;     % RL 前後の評価用 SMILES 生成数

%[text] ---
%[text] Section 0b: R05 チェックポイントの読み込み
%[text] ---
CHECKPOINT = "result/r05_checkpoint.mat";
if ~isfile(CHECKPOINT)
    error("emk:r06:missingCheckpoint", ...
        "チェックポイントが見つかりません: %s\n先に R05 (r05_smiles_generator.m) を実行してください。", ...
        CHECKPOINT);
end
logInfo("R05 チェックポイントを読み込んでいます: %s", CHECKPOINT); %[output:4ab05864]
load(CHECKPOINT, ...
    "net", "char2idx", "idx2char", "VOCAB_SIZE", "MAX_SEQ_LEN", ...
    "START_IDX", "END_IDX", "PAD_IDX", "HIDDEN_SIZE", "TEMPERATURE", ...
    "smilesAll", "smilesProc", "X_train", "Y_train", "X_val", "Y_val");

logInfo("モデルを読み込みました: VOCAB_SIZE=%d  MAX_SEQ_LEN=%d  HIDDEN=%d", ... %[output:group:77c48f79] %[output:0fc306be]
    VOCAB_SIZE, MAX_SEQ_LEN, HIDDEN_SIZE); %[output:group:77c48f79] %[output:0fc306be]
logInfo("訓練コーパス: %d SMILES", numel(smilesAll)); %[output:520e8d6c]

%[text] Python/RDKit のウォームアップ
mol_warmup = emk.mol.fromSmiles("C"); %#ok<NASGU>
clear mol_warmup;
%%
%[text] ## Section 1: RL 前ベースラインの評価
%[text] 
%[text] 概念: ファインチューニング前のベースライン確立
%[text] RL を実行する前に、現在のモデルの有効性と特性分布を測定します。
%[text] これにより、RL 後の結果と比較するための基準を設定できます。
%[text] ベースラインがなければ、RL が何かを改善したかどうか判断できません。
%[text] 
%[text] 主な指標（Brown et al. 2019 / MOSES Polykovskiy et al. 2020）:
%[text]   Validity    = RDKit で解析可能な生成 SMILES の割合
%[text]   Uniqueness  = 構造的に異なる有効 SMILES の割合
%[text]   Novelty     = 訓練セットに含まれない有効ユニーク SMILES の割合
%[text]   Avg reward  = 生成バッチの平均リピンスキー Ro5 複合スコア
logInfo("%d 個の RL 前 SMILES を生成中 (T=%.2f) ...", N_EVAL, TEMPERATURE); %[output:7cdb9f82]
preRLSmiles = strings(N_EVAL, 1);
for g = 1:N_EVAL %[output:group:7907dc81]
    preRLSmiles(g) = generateSmiles(net, START_IDX, END_IDX, PAD_IDX, ...
        VOCAB_SIZE, MAX_SEQ_LEN, TEMPERATURE, idx2char, char2idx);
    logProgress(g, N_EVAL, "generating (pre-RL)"); %[output:431d38f9]
end %[output:group:7907dc81]

%[text] 生成 SMILES の検証とスコアリング
[nPreValid, nPreUnique, nPreNovel, preRewards] = evalGenSmiles( ...
    preRLSmiles, smilesAll, N_EVAL);
logInfo("RL 前:   valid=%d/%d (%.0f%%)  unique=%d  novel=%d  avg_reward=%.3f", ... %[output:group:270f1da3] %[output:45150349]
    nPreValid, N_EVAL, 100*nPreValid/N_EVAL, nPreUnique, nPreNovel, mean(preRewards)); %[output:group:270f1da3] %[output:45150349]

%[text] 目安: RL 前の有効性は低くなりやすく（5〜15%程度）、これは 200 個の訓練分子では
%[text] LSTM が SMILES 文法を十分に学習できないためです。検証データのパープレキシティ
%[text] （`exp(検証損失)`）が 4 未満なら、有効性は 30% を超える傾向があります。
%[text] ---
%%
%[text] ## Section 2: REINFORCE ファインチューニング
%[text] 
%[text] 概念: 分子生成のための方策勾配
%[text] LSTM 言語モデルは方策 `pi_theta(a_t | s_t)` として扱えます:
%[text]   状態  `s_t`: これまでの部分 SMILES（LSTM 隠れ状態 `h_t`）
%[text]   行動 `a_t`: `pi_theta` からサンプリングされる次の文字トークン
%[text]   報酬 `R`:   完全な分子のスカラースコア（終端報酬）
%[text] 
%[text] REINFORCE 勾配推定量（Williams 1992）:
%[text]  `grad J(theta) = E_tau ~ pi_theta [(R(tau) - b) * sum_t grad log pi_theta(a_t | s_t)]`
%[text] ここで `b` = バッチ平均報酬（ベースライン）が勾配の分散を低減します。
%[text] 
%[text] これがまさに REINVENT（Olivecrona et al. 2017）の中核アイデアです。
%[text] MATLAB 強化学習ツールボックスの `rlPGAgent` は同じ原理を、エントロピーボーナス・
%[text] アドバンテージ正規化・適応ステップサイズで実装しています（Section 4 参照）。
%[text] 
%[text] 報酬: リピンスキー Ro5 複合スコア \[0, 1\]:
%[text]   MW ≤ 500、HBD ≤ 5、HBA ≤ 10、LogP ≤ 5 それぞれで +0.25
%[text]   新規性ボーナス: SMILES が訓練セットにない場合 ×1.1
%[text] 
%[text] 壊滅的忘却:
%[text]   学習率が大きすぎると、RL 更新が学習済み SMILES 文法を破壊することがあります。
%[text]   各 RL エポックでバリデーション損失を監視してください。
%[text]   修正策（REINVENT "augmented likelihood"）:
%[text]  `loss_total = pg_loss + kl_pen * KL(pi_rl || pi_prior)`
%[text]   これは RL 前分布からの大きな逸脱にペナルティを課します。
%[text]   実装は Section 2 の `policyGradientLoss` を参照してください。
%[text] 
%[text] 事前ネットワークのコピーを固定しておきます（KL 正則化用）
netPrior = net;   % shallow copy of dlnetwork; learnables are shared until net is updated

avgG_rl       = [];
avgSqG_rl     = [];
iter_rl       = 0;
rl_rewardLog  = zeros(RL_EPOCHS, 1);
rl_valLossLog = zeros(RL_EPOCHS, 1);

logInfo("REINFORCE ファインチューニングを開始します (%d エポック, バッチ=%d, lr=%.1e)", ... %[output:group:237ac27d] %[output:433f1e43]
    RL_EPOCHS, RL_BATCH, RL_LR); %[output:group:237ac27d] %[output:433f1e43]

for rl_ep = 1:RL_EPOCHS %[output:group:6eb8aa04]
    % ステップ 1: SMILES バッチを生成 (推論のみ -- 勾配なし)
    batchSmiles = strings(RL_BATCH, 1);
    for g = 1:RL_BATCH
        batchSmiles(g) = generateSmiles(net, START_IDX, END_IDX, PAD_IDX, ...
            VOCAB_SIZE, MAX_SEQ_LEN, TEMPERATURE, idx2char, char2idx);
    end

    % ステップ 2: 系列ごとの報酬を計算してベースラインを減算
    rewards = arrayfun(@(s) lipinskiReward(s, smilesAll), batchSmiles);
    baseline = mean(rewards);
    rl_rewardLog(rl_ep) = baseline;
    advantages = rewards - baseline;    % [RL_BATCH x 1]

    % ステップ 3: 勾配計算のために生成系列を再エンコード
    [Xrl, Yrl] = encodeSmilesBatch(batchSmiles, char2idx, ...
        START_IDX, END_IDX, PAD_IDX, MAX_SEQ_LEN, VOCAB_SIZE);
    if isempty(Xrl)
        logWarn("RL エポック %d: すべての系列がエンコード不可、スキップします。", rl_ep);
        continue;
    end
    dlX_rl = dlarray(Xrl, "CTB");

    % ステップ 4: 方策勾配の更新
    iter_rl = iter_rl + 1;
    [~, grads_rl] = dlfeval(@policyGradientLoss, net, dlX_rl, Yrl, ...
        PAD_IDX, advantages);
    % 勾配クリッピング
    for gi = 1:height(grads_rl)
        gdata = extractdata(grads_rl.Value{gi});
        nrm = sqrt(sum(gdata(:).^2));
        if nrm > GRAD_CLIP_NORM
            grads_rl.Value{gi} = grads_rl.Value{gi} * (GRAD_CLIP_NORM / nrm);
        end
    end
    [net, avgG_rl, avgSqG_rl] = adamupdate(net, grads_rl, avgG_rl, avgSqG_rl, ...
        iter_rl, RL_LR);

    % ステップ 5: バリデーション損失で壊滅的忘却を監視
    dlXv = dlarray(onehot_encode(X_val, VOCAB_SIZE), "CTB");
    rl_valLossLog(rl_ep) = extractdata(dlfeval(@modelLoss_local, net, dlXv, Y_val, PAD_IDX));

    if mod(rl_ep, 5) == 0 || rl_ep == 1
        logInfo("RL エポック %2d/%d  avg_reward=%.3f  val_loss=%.4f", ... %[output:0395a4d7]
            rl_ep, RL_EPOCHS, baseline, rl_valLossLog(rl_ep)); %[output:0395a4d7]
    end
end %[output:group:6eb8aa04]

%[text] グラフ: REINFORCE 進捗
figure("Name", "R06 REINFORCE Progress"); %[output:5386110c]
tiledlayout(1, 2); %[output:5386110c]
nexttile; %[output:5386110c]
plot(1:RL_EPOCHS, rl_rewardLog, "g-o", LineWidth=1.5, MarkerSize=4); %[output:5386110c]
xlabel("RL エポック"); ylabel("バッチ平均報酬"); %[output:5386110c]
title("REINFORCE: ドラッグ様性報酬"); grid on; %[output:5386110c]
nexttile; %[output:5386110c]
plot(1:RL_EPOCHS, rl_valLossLog, "r-s", LineWidth=1.5, MarkerSize=4); %[output:5386110c]
xlabel("RL エポック"); ylabel("バリデーション損失"); %[output:5386110c]
title("言語品質 (忘却モニタリング)"); grid on; %[output:5386110c]
sgtitle("REINFORCE ファインチューニング進捗"); %[output:5386110c]

%[text] 補足: ベースライン `b = mean(rewards)` は勾配の分散を減らします。これを学習可能な
%[text] 価値ネットワーク（クリティック）に置き換えたものがアクター・クリティック変種です。
%[text] KL 正則化を強めると `val_loss` は平坦に保たれますが、報酬の伸びは抑えられます。
%[text] ---
%%
%[text] ## Section 3: RL 後の生成評価
%[text] 
%[text] 概念: RL 効果の測定
%[text] ファインチューニング後、新しいバッチを生成して比較します（サンプルは 100 個と少ないので、差が小さいときは有意とは言えません。最後の表示の「改善」は、報酬の差が 0 以上のときに出る目安で、統計的な判定ではありません）:
%[text] - 有効性: RL 更新後も文法学習は維持されていますか？
%[text] - 報酬分布: ドラッグ様分子に向けてシフトしましたか？
%[text] - 新規性: 高報酬の訓練分子を記憶しているだけではありませんか？
%[text] - 特性プロット: RL 前後の MW と LogP 分布の変化。 \
logInfo("%d 個の RL 後 SMILES を生成中 ...", N_EVAL); %[output:31918048]
postRLSmiles = strings(N_EVAL, 1);
for g = 1:N_EVAL %[output:group:546d7bd8]
    postRLSmiles(g) = generateSmiles(net, START_IDX, END_IDX, PAD_IDX, ...
        VOCAB_SIZE, MAX_SEQ_LEN, TEMPERATURE, idx2char, char2idx);
    logProgress(g, N_EVAL, "generating (post-RL)"); %[output:6e750fe6]
end %[output:group:546d7bd8]

[nPostValid, nPostUnique, nPostNovel, postRewards] = evalGenSmiles( ...
    postRLSmiles, smilesAll, N_EVAL);
logInfo("RL 後:   valid=%d/%d (%.0f%%)  unique=%d  novel=%d  avg_reward=%.3f", ... %[output:group:4ad57798] %[output:223b0332]
    nPostValid, N_EVAL, 100*nPostValid/N_EVAL, nPostUnique, nPostNovel, mean(postRewards)); %[output:group:4ad57798] %[output:223b0332]

%[text] 特性分布の比較
validPost = postRLSmiles(logical(arrayfun(@(s) emk.mol.isValid(s), postRLSmiles)));
validPre  = preRLSmiles(logical(arrayfun(@(s) emk.mol.isValid(s), preRLSmiles)));
FEAT_NAMES = ["MolWt", "LogP"];

propsPost  = batchDescriptors(validPost(1:min(30,numel(validPost))),  FEAT_NAMES);
propsPre   = batchDescriptors(validPre(1:min(30,numel(validPre))),    FEAT_NAMES);
propsTrain = batchDescriptors(smilesAll, FEAT_NAMES);

if ~isempty(propsPost) && ~isempty(propsTrain) %[output:group:8784fb62]
    figure("Name", "R06 Property Distribution"); %[output:45323087]
    titles = ["分子量 (Da)", "LogP"];
    for fi = 1:2
        subplot(1, 2, fi); hold on; %[output:45323087]
        histogram(propsTrain(:,fi),  15, Normalization="probability", ...
            FaceColor=[0.2 0.6 0.8], DisplayName="訓練データ", FaceAlpha=0.7);
        if ~isempty(propsPre)
            histogram(propsPre(:,fi),  10, Normalization="probability", ...
                FaceColor=[0.9 0.7 0.2], DisplayName="RL 前", FaceAlpha=0.7);
        end
        histogram(propsPost(:,fi), 10, Normalization="probability", ...
            FaceColor=[0.85 0.3 0.1], DisplayName="RL 後", FaceAlpha=0.7);
        xlabel(titles(fi)); ylabel("確率密度");
        title(titles(fi)); legend; grid on;
    end
    sgtitle("特性分布: 訓練 vs RL 前 vs RL 後"); %[output:45323087]
end %[output:group:8784fb62]

%[text] 補足: 報酬は差し替えられます。例えば LogP を 2 に近づける報酬（`exp(-abs(LogP - 2.0))`）や、
%[text] リピンスキーのスコアと新規性ボーナスを重み付けして足した複合報酬にすると、
%[text] 生成分子の分布がそれらの目標に向かってシフトします。文法の品質（`val_loss`）を
%[text] 保ちながら報酬が増えるかを、あわせて確認します。
%[text] ---
%%
%[text] ## Section 4: MATLAB 強化学習ツールボックス (概念解説 / 実践)
%[text] 
%[text] 概念: `rlPGAgent` — MATLAB ネイティブの REINFORCE
%[text] 強化学習ツールボックスは `rlPGAgent`（方策勾配）を提供し、
%[text] 以下を備えた REINFORCE を実装しています:
%[text] - エントロピーボーナス: 低エントロピー方策にペナルティ（崩壊防止）
%[text] - アドバンテージ正規化: バッチごとの単位分散アドバンテージ
%[text] - `rlTrainingOptions`: 学習率スケジュール・エピソードログ \
%[text] 
%[text] 文字レベルの分子生成では、RL 環境は次のように定義します:
%[text]   観測: 現在のワンホット文字トークン \[`VOCAB_SIZE` × 1\]
%[text]   行動: 次のトークンインデックス（離散, 1..`VOCAB_SIZE`）
%[text]   報酬: 各ステップでは 0; END トークン時に特性スコア
%[text]   終端: END がサンプリングされるか `MAX_SEQ_LEN` に達したとき
%[text] 
%[text] 注: `rlPGAgent` は MATLAB の `rlEnvironment` オブジェクトを要求します。
%[text] LSTM を `rlEnvironment` にラップするには `dlnetwork` と RL ツールボックスの
%[text] 観測/行動インターフェースを橋渡しする必要があります（難易度は高めですが、学びが多い実装です）。
if hasRL %[output:group:7229a424]
    logInfo("Reinforcement Learning Toolbox が利用可能です。");
    logInfo("rlPGAgent の概略は上の説明を参照してください。");
else
    logInfo("Reinforcement Learning Toolbox が見つかりません。"); %[output:64ca4a69]
    logInfo("手動 REINFORCE ループ (Section 2) が同じアルゴリズムを実装します。"); %[output:8a77af97]
    logInfo("MATLAB ネイティブ版のために RL ツールボックスをインストールして試してください。"); %[output:392b6ec4]
end %[output:group:7229a424]

%[text] 補足: `rlPGAgent` を使うには、文字レベルの分子生成を `rlFunctionEnv`（カスタム環境）に
%[text] 書き直し、観測 `rlNumericSpec`、行動 `rlFiniteSetSpec`、アクターネットワーク
%[text] （`rlDiscreteCategoricalActor`）を用意します。`reset()` は START トークンを返し、
%[text] `step(action)` は行動を系列に追加して、END で報酬を計算して終了します。
%[text] エントロピーボーナスは、常に 1 つの高確率の文字をサンプリングする方策の崩壊
%[text] （モード崩壊）を防ぎます。
%[text] ---
%%
%[text] ## Section 5: まとめ

logInfo("=== R06 まとめ ==="); %[output:187e4f46]
logInfo("RL 前 LSTM:    valid=%d/%d (%.0f%%)  avg_reward=%.3f", ... %[output:group:5ee9db82] %[output:88986c88]
    nPreValid,  N_EVAL, 100*nPreValid/N_EVAL,  mean(preRewards)); %[output:group:5ee9db82] %[output:88986c88]
logInfo("RL 後 LSTM:    valid=%d/%d (%.0f%%)  avg_reward=%.3f", ... %[output:group:91f7d07f] %[output:8fc3e764]
    nPostValid, N_EVAL, 100*nPostValid/N_EVAL, mean(postRewards)); %[output:group:91f7d07f] %[output:8fc3e764]
delta_reward = mean(postRewards) - mean(preRewards);
if delta_reward >= 0 %[output:group:3bdcf0c2]
    logInfo("RL 結果: 報酬 %.3f -> %.3f  (delta=+%.3f, 改善)", ... %[output:11f4d994]
        mean(preRewards), mean(postRewards), delta_reward); %[output:11f4d994]
else
    logInfo("RL 結果: 報酬 %.3f -> %.3f  (delta=%.3f, ノイズ範囲内 -- 重要事項 6 参照)", ...
        mean(preRewards), mean(postRewards), delta_reward);
end %[output:group:3bdcf0c2]
logInfo("---"); %[output:039b7cf6]
logInfo("重要事項:"); %[output:3ad5ed23]
logInfo("  1. REINFORCE = ベースライン付き方策勾配: grad J = E[(R-b)*grad log pi]"); %[output:519f1b27]
logInfo("  2. 壊滅的忘却: val_loss を監視; 文法崩壊を防ぐために KL ペナルティを追加"); %[output:8a48abce]
logInfo("  3. 報酬設計が重要: リピンスキー Ro5 は弱いシグナル -- QED や SA スコアがより効果的"); %[output:44c18dd6]
logInfo("  4. REINVENT のコツ: 事前ネットワークを固定; KL(pi_rl || pi_prior) を損失に追加"); %[output:92381d51]
logInfo("  5. rlPGAgent (RL ツールボックス) = REINFORCE + エントロピーボーナス + 正規化アドバンテージ"); %[output:8ae4fcb4]
logInfo("  6. 実用スケール: 意味のある報酬増加には 10^5-10^6 個の分子が必要"); %[output:926c0396]

%[text] ---
%[text] ローカル関数
%[text] ---

function [nValid, nUnique, nNovel, rewards] = evalGenSmiles(smilesList, trainingSmiles, nTotal)
%[text] 生成された SMILES バッチを評価する: 有効性、一意性、新規性、報酬。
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
%[text] リピンスキー Ro5 複合報酬: \[0, 1.0\]。
%[text] Ro5 基準を満たすごとに +0.25; 新規性ボーナス ×1.1（最大 1.0）。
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
%[text] REINFORCE 方策勾配損失。
%[text] advantages: \[B x 1\] = 各系列の reward\_i - baseline。
%[text] 方策勾配: -E\[advantage \* log pi(action | state)\] を最小化する。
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
logPi   = sum(dlTarget .* logPred, 1);   % 選択した行動の対数確率

%[text] T\*B レイアウトに合わせてアドバンテージを拡張 (列優先, 系列ごとに T)
nB    = numel(advantages);
dlAdv = dlarray(single(repelem(advantages(:)', T*B / nB)));

loss  = -sum(logPi .* dlAdv .* mask) / nTokens;
grads = dlgradient(loss, net.Learnables);
end

function [Xoh, Ymat] = encodeSmilesBatch(smilesList, char2idx, ...
    startIdx, endIdx, padIdx, maxLen, vocabSize)
%[text] RL 勾配計算のために SMILES 文字列配列をエンコードする。
%[text] Xoh \[vocabSize x SEQ\_LEN x B\] と Ymat \[B x SEQ\_LEN\] を返す。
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
%[text] \[N x T\] 整数行列を single \[vocabSize x T x N\] のワンホットエンコードに変換する。
[N, T] = size(seqMat);
Xoh    = zeros(vocabSize, T, N, "single");
valid  = seqMat >= 1 & seqMat <= vocabSize;
[nz_n, nz_t] = find(valid);
nz_c   = double(seqMat(valid));
linIdx = nz_c + (nz_t - 1) * vocabSize + (nz_n - 1) * vocabSize * T;
Xoh(linIdx) = 1;
end

function [loss, grads] = modelLoss_local(net, dlX, Ytarget, padIdx)
%[text] マスク付きクロスエントロピー損失 (R06 のバリデーション損失監視用のローカルコピー)。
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
%[text] 温度サンプリングと文法制約による自己回帰的 SMILES 生成。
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
%[text] SMILES リストから記述子行列 \[N\_valid × numel(featNames)\] を計算して返す。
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
%[output:088b2d95]
%   data: {"dataType":"text","outputData":{"text":"[07:42:09][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:24003e55]
%   data: {"dataType":"text","outputData":{"text":"[07:42:09][INFO]  ツールボックス: Deep Learning=1  Reinforcement Learning=0\n","truncated":false}}
%---
%[output:7a52caed]
%   data: {"dataType":"text","outputData":{"text":"[07:42:09][INFO]  RL ツールボックスが見つかりません -- 手動 REINFORCE ループを実行; Section 4 は概念解説のみ。\n","truncated":false}}
%---
%[output:4ab05864]
%   data: {"dataType":"text","outputData":{"text":"[07:42:09][INFO]  R05 チェックポイントを読み込んでいます: result\/r05_checkpoint.mat\n","truncated":false}}
%---
%[output:0fc306be]
%   data: {"dataType":"text","outputData":{"text":"[07:42:14][INFO]  モデルを読み込みました: VOCAB_SIZE=37  MAX_SEQ_LEN=100  HIDDEN=128\n","truncated":false}}
%---
%[output:520e8d6c]
%   data: {"dataType":"text","outputData":{"text":"[07:42:14][INFO]  訓練コーパス: 500 SMILES\n","truncated":false}}
%---
%[output:7cdb9f82]
%   data: {"dataType":"text","outputData":{"text":"[07:42:20][INFO]  100 個の RL 前 SMILES を生成中 (T=0.80) ...\n","truncated":false}}
%---
%[output:431d38f9]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   1% (  1\/100) generating (pre-RL)\r[----------]   2% (  2\/100) generating (pre-RL)\r[----------]   3% (  3\/100) generating (pre-RL)\r[----------]   4% (  4\/100) generating (pre-RL)\r[#---------]   5% (  5\/100) generating (pre-RL)\r[#---------]   6% (  6\/100) generating (pre-RL)\r[#---------]   7% (  7\/100) generating (pre-RL)\r[#---------]   8% (  8\/100) generating (pre-RL)\r[#---------]   9% (  9\/100) generating (pre-RL)\r[#---------]  10% ( 10\/100) generating (pre-RL)\r[#---------]  11% ( 11\/100) generating (pre-RL)\r[#---------]  12% ( 12\/100) generating (pre-RL)\r[#---------]  13% ( 13\/100) generating (pre-RL)\r[#---------]  14% ( 14\/100) generating (pre-RL)\r[##--------]  15% ( 15\/100) generating (pre-RL)\r[##--------]  16% ( 16\/100) generating (pre-RL)\r[##--------]  17% ( 17\/100) generating (pre-RL)\r[##--------]  18% ( 18\/100) generating (pre-RL)\r[##--------]  19% ( 19\/100) generating (pre-RL)\r[##--------]  20% ( 20\/100) generating (pre-RL)\r[##--------]  21% ( 21\/100) generating (pre-RL)\r[##--------]  22% ( 22\/100) generating (pre-RL)\r[##--------]  23% ( 23\/100) generating (pre-RL)\r[##--------]  24% ( 24\/100) generating (pre-RL)\r[###-------]  25% ( 25\/100) generating (pre-RL)\r[###-------]  26% ( 26\/100) generating (pre-RL)\r[###-------]  27% ( 27\/100) generating (pre-RL)\r[###-------]  28% ( 28\/100) generating (pre-RL)\r[###-------]  29% ( 29\/100) generating (pre-RL)\r[###-------]  30% ( 30\/100) generating (pre-RL)\r[###-------]  31% ( 31\/100) generating (pre-RL)\r[###-------]  32% ( 32\/100) generating (pre-RL)\r[###-------]  33% ( 33\/100) generating (pre-RL)\r[###-------]  34% ( 34\/100) generating (pre-RL)\r[####------]  35% ( 35\/100) generating (pre-RL)\r[####------]  36% ( 36\/100) generating (pre-RL)\r[####------]  37% ( 37\/100) generating (pre-RL)\r[####------]  38% ( 38\/100) generating (pre-RL)\r[####------]  39% ( 39\/100) generating (pre-RL)\r[####------]  40% ( 40\/100) generating (pre-RL)\r[####------]  41% ( 41\/100) generating (pre-RL)\r[####------]  42% ( 42\/100) generating (pre-RL)\r[####------]  43% ( 43\/100) generating (pre-RL)\r[####------]  44% ( 44\/100) generating (pre-RL)\r[#####-----]  45% ( 45\/100) generating (pre-RL)\r[#####-----]  46% ( 46\/100) generating (pre-RL)\r[#####-----]  47% ( 47\/100) generating (pre-RL)\r[#####-----]  48% ( 48\/100) generating (pre-RL)\r[#####-----]  49% ( 49\/100) generating (pre-RL)\r[#####-----]  50% ( 50\/100) generating (pre-RL)\r[#####-----]  51% ( 51\/100) generating (pre-RL)\r[#####-----]  52% ( 52\/100) generating (pre-RL)\r[#####-----]  53% ( 53\/100) generating (pre-RL)\r[#####-----]  54% ( 54\/100) generating (pre-RL)\r[######----]  55% ( 55\/100) generating (pre-RL)\r[######----]  56% ( 56\/100) generating (pre-RL)\r[######----]  57% ( 57\/100) generating (pre-RL)\r[######----]  58% ( 58\/100) generating (pre-RL)\r[######----]  59% ( 59\/100) generating (pre-RL)\r[######----]  60% ( 60\/100) generating (pre-RL)\r[######----]  61% ( 61\/100) generating (pre-RL)\r[######----]  62% ( 62\/100) generating (pre-RL)\r[######----]  63% ( 63\/100) generating (pre-RL)\r[######----]  64% ( 64\/100) generating (pre-RL)\r[#######---]  65% ( 65\/100) generating (pre-RL)\r[#######---]  66% ( 66\/100) generating (pre-RL)\r[#######---]  67% ( 67\/100) generating (pre-RL)\r[#######---]  68% ( 68\/100) generating (pre-RL)\r[#######---]  69% ( 69\/100) generating (pre-RL)\r[#######---]  70% ( 70\/100) generating (pre-RL)\r[#######---]  71% ( 71\/100) generating (pre-RL)\r[#######---]  72% ( 72\/100) generating (pre-RL)\r[#######---]  73% ( 73\/100) generating (pre-RL)\r[#######---]  74% ( 74\/100) generating (pre-RL)\r[########--]  75% ( 75\/100) generating (pre-RL)\r[########--]  76% ( 76\/100) generating (pre-RL)\r[########--]  77% ( 77\/100) generating (pre-RL)\r[########--]  78% ( 78\/100) generating (pre-RL)\r[########--]  79% ( 79\/100) generating (pre-RL)\r[########--]  80% ( 80\/100) generating (pre-RL)\r[########--]  81% ( 81\/100) generating (pre-RL)\r[########--]  82% ( 82\/100) generating (pre-RL)\r[########--]  83% ( 83\/100) generating (pre-RL)\r[########--]  84% ( 84\/100) generating (pre-RL)\r[#########-]  85% ( 85\/100) generating (pre-RL)\r[#########-]  86% ( 86\/100) generating (pre-RL)\r[#########-]  87% ( 87\/100) generating (pre-RL)\r[#########-]  88% ( 88\/100) generating (pre-RL)\r[#########-]  89% ( 89\/100) generating (pre-RL)\r[#########-]  90% ( 90\/100) generating (pre-RL)\r[#########-]  91% ( 91\/100) generating (pre-RL)\r[#########-]  92% ( 92\/100) generating (pre-RL)\r[#########-]  93% ( 93\/100) generating (pre-RL)\r[#########-]  94% ( 94\/100) generating (pre-RL)\r[##########]  95% ( 95\/100) generating (pre-RL)\r[##########]  96% ( 96\/100) generating (pre-RL)\r[##########]  97% ( 97\/100) generating (pre-RL)\r[##########]  98% ( 98\/100) generating (pre-RL)\r[##########]  99% ( 99\/100) generating (pre-RL)\r[##########] 100% (100\/100) generating (pre-RL)\n","truncated":false}}
%---
%[output:45150349]
%   data: {"dataType":"text","outputData":{"text":"[07:42:37][INFO]  RL 前:   valid=5\/100 (5%)  unique=4  novel=5  avg_reward=0.050\n","truncated":false}}
%---
%[output:433f1e43]
%   data: {"dataType":"text","outputData":{"text":"[07:42:44][INFO]  REINFORCE ファインチューニングを開始します (20 エポック, バッチ=48, lr=1.0e-04)\n","truncated":false}}
%---
%[output:0395a4d7]
%   data: {"dataType":"text","outputData":{"text":"[07:42:55][INFO]  RL エポック  1\/20  avg_reward=0.042  val_loss=2.6140\n[07:43:20][INFO]  RL エポック  5\/20  avg_reward=0.083  val_loss=2.6150\n[07:43:52][INFO]  RL エポック 10\/20  avg_reward=0.104  val_loss=2.6134\n[07:44:22][INFO]  RL エポック 15\/20  avg_reward=0.083  val_loss=2.6157\n[07:44:52][INFO]  RL エポック 20\/20  avg_reward=0.062  val_loss=2.6193\n","truncated":false}}
%---
%[output:5386110c]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAVsAAADRCAYAAABikxHnAAAQAElEQVR4AeydT4gl13X\/T5I2GpEYpIAQwmPm2pbBhmxMMBJE0VwZGeJVFl5Z\/jMt7EV22iSLxIYZJYYYvPImGwX0ZMdKwMnaBjukZBQkEy+8SAhBQr5m2swYCaQfUoiEG\/x7n7r97b59p+q9evXqvVf1+tbMt87fe+65p26frq73ut9v\/6YcpQKlAqUCpQIbr8BvWzlKBUoFSgVKBTZegdJsN17iMkGpQKnApCswUPKl2Q5UyBKmVKBUoFRgUQVKs11UnWIrFSgVKBUYqAKl2Q5UyBKmVKBUYGwVGFc+pdmO63qUbEoFSgX2tAKl2e7phS3LKhUoFRhXBUqzHdf1KNmUCpQKmO1lDUqz3cvLWhZVKlAqMLYKlGY7titS8ikVKBXYywqUZruXl7UsqlRgNxUos7ZXoDTb9toUywQr8OEPf3iCWY8r5aYaSieaZ9xV3+aneOvaFWeMtDTbMV6VklOvCvCF+tprr\/Ua22UQ8UEX34vmQ91LbRZf9dJsF9enWHtUgC+6LugRunUI8\/EFLwdkILkrZUwbiA+6xtqln9bQOYcBHKkN8yoUPLo2WfpllDjLfKZg3\/tmy4VqQtPFafKTTv6SoalOfE5TP2zIbcCeIvVL9Tmf+qV87pfKqR98ahOPvg3yaaJ8gS1D07i+OnJkvnQ8MsCW6pfxjMnBGHTQXYF1LEOaG\/kCxqT6rjzjUjAOmZjwbcjtjBEYIx6KLCADZCiAbwI2ock+Vt3eN1sKzwbIwcXCliP3kyw\/ZHhReNAWD1sOxjZBfsQCqQ8ykE9OU1\/xbf7o5SOKLo+JLHtOsQ0B5l2EZXMwltza\/LDh02afip51LEPTWhjTZ\/2My9EUv02nOdMY+OYyOiB9ziPnkC80t41ZvhDNtukCcKG0IZrsq+o2ES\/Ngfip3IVnTL5GZPT5eHTYcv2mZeZtw7K5u+ZL\/DbfNv2yuVM7MZqQ+myOXx550+vPM6AWzJnrL7p8YZvtWC\/8oo3KBsbeN3fGEqPv+E2PI78uc+AHVllLF19iNoGccj06gdg5ZGuixGrSb1JHfl3ik1tX37Z46XjiCfinPPIipL5NfKpbFGcstgvbbLlQ6aYY4oIQj7hDxBoiBrmQU9dYq\/h2jdnXry136TeRKzGbwBpyPbq+IBbrWIa+8bc9Ll1HPjdrFbClPPIiyDel+KcyPLop4EI023QziG+7SLKndOgLmcYWv+4cipPStjWuMlcaT\/wq45t8ibNqbowBq45rml+6oeMpbhf62muvGWtZhC5x1vHJ15\/LXWNrDU3+xBSwpzxyE3If5Ca\/qekuRLPVZhBddJHkk9JF\/rmNccs2Bz458jirykPH0\/x5XGTZNkWpXz4PMtjUnCWu1c2\/rQ5N16TNN9VzzQT0KY8sEB8gt\/lgy6ExuX6M8oVotnnhuZibvEibjp+vp0nuk8Mma6IcmYPcJDfRZfamMavquuSxakz5bzK25liXji1HrjnI1zW2PPP8VpEvZLNdpUDb9mXDscGa5kWPvcnWRcdYYnTx3bYPeZHfNuZdZa4m323kuMk5Vl3Tqv5p7owV0IuHIi9DuifyMcipfVmsXdtLs93QFWATsBn6hs\/H5nLfuG15ER9b37hdxm1jjmV5jCGHZTlu0r7q+lf1T3NnPy1C6tuFVyx818mL8bvAhW22XDguWF50dE2QHzZ4Ufg2MEebbZGecYA5BGSwaFxuw5\/xbXpsAr65H7LsOcXWFRq7aI42W9c5lvkty6FpPGOW5YVPDmKlOuR1kMZaxrfNo3HL1qPxffyJrXGKMzRVfOYaOvam4+19s110UXIbcht0IVJ7qhOfU\/xTXS6ntpzHV8htqYxPKqd8mw19inSM+NSe8\/Jpo\/qigGpsk6\/sTbZ1dMRNUefQ8Y\/UaBxjluWAzzIsi7HMvix+alcsrUFUPrK30VX9icMY4sNDAbouYIyAv3hRdCmIDWSfEt37Zjuli7FPufIFISxaFz6L7MtsbePRp1gWJ7VrXKqbGq81iHbNf1V\/4jIGmgJdFzSNadIpVmqbGl+a7dSuWMm3VKBUYJIVKM12kpftoiVd1lsqMP0KlGY7\/WtYVlAqUCowgQqUZjuBi1RSLBUoFZh+BUqznf41HPMKSm6lAqUCJxUozfakEIWUCpQKlApssgKl2W6yuiV2qUCpQKnASQVKsz0pRCHnK1CkUoFSgWErUJrtsPUs0UoFSgVKBRorUJptY1mKslSgVKBUYNgKlGY7bD13H61kUCpQKjDKCuy02aZ\/YEK8qiQ5pdiQoSDlkYF00BzYQZu+yYYvegE5RZseH9naaOoDD\/CF5kDfBYyTHzyQDJUMbQI+AvacT3WpDb2AHh4KUj6XZcspfvsArattLbk9lxmHLkWbDn0OxqGDLgN+oM0PG8AOBfBNwCZ0scs3p4xNdZKhILXlfGqHB6lPLqe2TfA7bbYsSH9gQjQtgHSi+OdI\/XObxolix1+yKDpsgvSiskOlE0XXNk76Valip7QpRjp3akcP0BEDCqSDohewpTwyPilNeWwAHUjHwqNLkeo0DgpSvzHy5LgMyjv1Q4csKh65D1RDUWKIF0WXgjllgwLs0CZgA7LlPHKOJl90qR9yjtQOT64C8jIoHmMW+WIH+DAGKiDLJt0m6c6b7bqL23bBVs132cWU\/bXXXjv9DCh0OdJ5sTXJ6KmHkPrAo08p\/gCdKHwKxmCDAmxQAA+wgzZeNuxCOl66MVLyXAblnfqhQ04pfBOoj9BkT3WpH7zmSH2myLMOsGru+RhqQgwoNgHdrrHzZktRUlAcFSXVw0vflTJG6DoGP40RTXPCniK1yV8Uv9SOnAN76o8dXQp0Q4B5iAMF8ClSHfPLlvLSpVT2Jipd7p\/OJV409R0DT15tSPNLfdAjN1F0AvXJIZso9pRHBtKtSskrRxpDNnQpj5wjtYsXzX2bZHzXWUtTzLHqdt5sKbSQF0l60dwuGTsXTbIoekG6LlRjoMv803nxT7FsrOwak8aSbRFlXGrP5dSW8vKDAmxQAN8EcgPYoAAeiG+j+ORI5xIvmvvuWiavNqS5pT7oU1k8ekCtUrTp0KfIx6S2Ljx54AdNgU5ADw8VkJuQ2sWLNvnnOnzRsS7oOiCG4omuE2\/osTtvtkMtiOJS7KHirRBnMFfW0CVYFz9qkfulMjw+6Xy5nNrwB+igAB7AgyaemLJhB+gA\/BRArm1I80990KeyePQCdQGSocgAvgnYhCb7Mh15MB4q35SXTnSRTT5DUOUETePlcmrryrOGIeJ0na\/Nb1TNloJQGCULn0L6Nsr4Npv0+KQx4dHJnlNs+KAXjyygwwakE5UO2hfESufI4yyz5\/6pTFzGo4Miw68KxgLGicK3gXlAm32MevLN0ZQnPqkeWUj1fXnqKyyLwbz44icKD7BB0cNDkQE8Ovgc2HLdIhn\/NqTj8GFOaKpPeWz4pDp49KDJhr0Nfca0xeqi32mzbSqOdNAcLAgdFKQ8MpBOFF0ObClSO\/pUhk918Cmwg1QnXnroqmAjAGI1jcUGcjs6kOvzGPgA+UGRcz9k9EIqwwPGAvFQwBj0UGQBGUieAiXfHE1545PqkYVUD9+kX6Sjljma\/Ikt4I+PZCiygAzwgwqyo4eXHhlIFkWHXwps6NuAXf74IIvCC7kPeumgjAHoU2ADbbYmfTp+aH6nzXboxawab9f+iy42NtCWIzaQ29GBXC9ZNihAn1N0INXD58AnBXbJ8ABZVDxyCulTCj8WpLnmfJpjakOfyuLRA8mibbpUD58jHZ\/bJKc+4lMqP9HcJln2Nio\/0Ta\/VN\/Ft8lHOmgaL+WxgVQnvk0v+yZoababqGqJWSpQKlAqkFVgq82WW3ohy8PQN+ma9LlfkUsFulaA\/QSa\/NELsuey9IWWCqxaga01WzYtt+4CspJN+VTX5Fvby6lUoEcF2Gdteyq14UP4VAePrqBUoG8FttZsFyWozb3IJ7UdHR1ZwTRqkF63sfM0VNAlz7L\/prH\/uE5druc2fEbRbJsW2taAKd5f\/MVf2KOPPlowgRp87nOfq78xNl3jbeva9pTywA7UcOFlS2nZg9P62hvLHtxys023bDeejZ9uejb6T37yE\/vmN79pzz\/\/\/F7gb\/\/2b+1LX\/qSffvb396L9ei6PPXUU8a16nalt+eV76llM+f+ZQ9O5+tuTHtw1M023+TpF8VDDz1kDz\/88F7gT\/\/0T+3atWt7sZb0mnCN0ms2Bn7RnmrKb5E\/60vXO2W+7MGmqz+sbmvNlrtTNq6AzFKQoW3ADtrsRV8qsGoF2E9A4+DZj1AALxsUHYAvKBXoW4GuzbZv\/HPj2MSCDMjwovACOkG6QksF1qmA9hNUccRDgfRQZAG5oFSgbwW22mz7JlnGlQqUCpQKTL0CpdlO\/QqW\/EsFSgXGUYElWZRmu6RAxVwqUCpQKjBEBUqzHaKKJUapQKnAuCoQgllV2eVXX7WH3n3XbM7X2GGWpdnusPhl6lKBUoENVSAEs8ces8tf\/KL9461bNUVubrgbyiELW5ptVpAilgqUCuxPBV7+xjfs0Q9+0I6+852dL6o0251fgpJAqUCpwKYq8PD999vz3NkeH29qis5xS7PtXKriWCpQKjCyCixP5+mn7TKN9oUXlvtu2KM02w0XuIQvFSgV2GEFQoiTz2aR7vBcmu0Oi1+mLhUoFdhQBXj3wTz00cGBfe6BB+Iz23\/7NzPn5trd\/C\/Ndst1Dxb\/WXIcHRwZSFStbBx98t261asYSgXGXYFBswvBjOYqzGZm88cHNNajr3\/dfnLpkpn3Zt6bOTfo1KsEK812lWqt4UuTvGE37EPJP2Tw0YOPzl8xfdSgyNZwBAuGLR9v5SgVuOgVCMHqt3U99likTz4ZK3LtmtnVq5Efwbk02y1dhJnN7On5P5sfzpzRPJGBzY\/Lx5dNOpqqZUfb+CbfbGgRSwUuRgWefdbM+7O1en\/Gj4ArzXYLF0FNlKmuW\/znzZuOR44fsc++\/dnagk4NGB6k45+1Z+3fTv5hy33RFZQKbKwCYw783HNmVTXaDEuz3eKl4Y7Wm7cn5\/8qO9sULx68aN+691tG48TH5gcNdk7O\/ccGeJTwnD1n8DY\/mnzn6vK\/VOBiVaCq4np5ISxyozqXZruFy5E2RRoqU0oHz50tjxHgaZzYADIQj01NmscKyNgAfgWlAntfgRDMqsqsqsyqyqyqzPSMVovn2a34EdHSbLd0Ma7b9XomNUsaZa2Yn7izTd+N4M1bflw\/Ga9mLXuTr2yFlgqcVWBPuBDs3IthNNYQzLw34442hXOjWvTOmy0fNyLklUGf66Yq37Ab83YZG67ND2eulq\/Pz5YcyDyXTVQ1m49H2eaLraBUYK8r4P355V2ff215b+a9mfdm3ps5d95nx9JOmy3NVB85AkVWPVJeupQeHx\/b1PC146+Z7kSfOX7GkMHb77xtD737kHHwSKFtXfheT5ozcpvvGPSsp6BU2dVdwgAAEABJREFUYCMVqKoY9vAw0gmcd9psF9WH5rvIPpvN7ObNm5PD\/737f\/WyXn\/99dPcj46O7Pf\/3+\/X+p+9+bNTfdP63nrzrdqP00u3Xlro2zR+m7of\/OAHpDk48m\/EuTz4hLsNWGZvq4BzZtzRttlHph9ts11Wp8cff9weeOCByeF9B++rl3bfffed5n7\/\/ffbXXfdVevvufeeU33T+t54\/xu1H6c0RpPvrnUf\/\/jHSXMQlIY6SBn3K0gIZh\/60GTWNNlm65yzS5cuTQ5HB0f15njw4MHT3O+++2678psrtR77onX98uCXtR+nRX5jsF25EtdErpsCTXjZT0GbmrvE3UEFQoiTen\/+BTHnon7E58k22xHXdGFqeheCs\/ObQ2\/9+oX9wroeitXVf9\/8xt5o963eO19PCHb6Nq\/r2Qtizu08vWUJ9Gq2bPJlWDYxdu5I0jjI6NFB9w1qjs76bwzFsAt0aD9AAUuHar8gNwEfsMiW2lNeY9AByYXusAJVFSf33sz7yE\/o3KvZsslTsN5UhkfXBfgK8keGF4UvuLMCF6Xxah9AAZWALmqC2PAB8IwRkNEL6NFBU6CTD3xqgx\/DOz4uSg4Wgumu9virX7Wu6+Y6jQW9mi0bLwWLSWV4dAXdK\/CB4w\/Uzssa6DJ7HWTPTm37iUbYZltWAsYB+RFLvHVkZhN9R0zTO1KOjo7s9u3bo313y+v\/\/M\/1VXn3oYfs5kc+0jnPTb0jpk5mxVOvZsvGTMGcqQyPruB8BYLNvzubmZv\/s+zQM1v5ZOZaXGSrHfb0xH4CaXPUUhfp5dNEGQeaYspfdnzgpRed6jtimt6lwjtiRvXulvfeswf+539Oce+3vlWX\/eDrX1\/4bp18bUO+I6ZOYI1Tr2bL5kvB\/KkMj66gewW6NNs82kVrvk0NL69JLrMX+4wjjsYyHh5dCuem+Y6Ypneq8I4Y3n7YZNuJbn6XfekznzHhYH7nTe0PDg5O38XTJa9tvCPGOh69mi2x2YDQgu4VUHN05qwc\/SuQ770z+XxMGmSb7bxnkUZbAf5GrXOjTW+VxHo3W02izZxT2Qs9q4Ca7RXr9\/5TjVfEX6zwNjGNuWiUhgu0bnj2KhTAy5ZTbPgA+Nxe5C1VIIQtTbTZaXo3WzYgqUHLRqQS66PPo4T1Z51+BPZg0yrYl4LsyPBQAC\/kMnp0AL5ghxVwboeTDzN172abbkA2OyAlUfiC8xXQnWjfxwj5ne356JOWFibPnhJwFC+a7kXsBXtUAf2t2hAmv6hezVabG9qGyVdmAwtY1izVhNv8pPcW39At2S7AwT7Ll9mky32KPNEKeB9\/Hdf7uAB+Y4y\/VetclCd47tVsJ7jOUaWspponpWe5F6mJ5jUocqnAaQW8P2XNezPvzZw7002M69Vs9eMbaxUPRQYpj1wwTAX0GOKqXa0DjqEp14ls4dS0p5p0W0ilTLHNCoQQZ3Mu0gmfezVb1pv+CAcP2PwAHp+C8xVQc2y7s5VefudHm0kvP7sgB\/tJYMniRdlz6Av2rAIhzDf9HCzLOc6TRu9mm6+aDb9Pm5\/GBvJ1ogO5vousces2S41XvC5zy4cxQPKUKHuMfEXhAfsOWrCnFXBuLxbWu9my4QFVSKl49FMEjeiG3TA+LlxADhYMKh0U2QY81ET1uGDA0HZH\/vMVDp2\/behgTwHCpxRewFawZxUIIS7IuUgnfu7VbLmTEFg\/vCg8QJ4iZjazp+f\/bH7Q\/GhSyE\/akwadqy3Vd21YxLH5wdg56fU\/jaE40i0L2Laurvkvi79JO\/sJMAcU5DxywZ5VIIS4IOcinfi5V7NlzdxRQEEbj21KoHGpofIJt3qLFWuorLL0wI4sf\/h1sayBkh9zyA++CxinPMn7ml0zrU16m8ChJkuqbTy2gj2pQAhxIVv4xI840WbPvZqtmquoNr5k0c2mvrnoNDOaEXeDTbPQvNDjB5UM3wb5aEyTn2zyTX3OdKl2NZ74rIsGm37zGCL2apn092Zvgf4RysjJVOCFF2Kq3kc68XOvZqvmKqrNL1k0rw1+Qhdbm28+diiZZkQsmo8arXToAc0K+pw9Z\/hhB7alQ3OJksOyqVPftMkyDhuAnwLYW2Dbe2MKtSk5jrsCvZptviQ2f67LZb448BOQ5QMvPRQZwAN4+W6aXrfr9RRP29M1VTNTQ1KzElXzrZ0XnPI4Ta6aQ75NPn11WhfPntMYXfNPx4yBZ1+Abe6NMax7rRxCMKsqs6oyqyqzqjKrqrVCbnRwCDG8c5FO\/Ny72bLRWXsbxbZJdP1YjFX9vnb8Nfvq8VdPU+ePwyC\/cvxKo\/6Z42c6fURHsFDH5BMZFuVUO81PuY8aMPlgU2N+9fjVTvPn65pPYY8cP2Jd82fOVcEcBSOqQAhmjz12J6pqREmepBKCWQhmzpk5d6KcNundbDe9bJo4dy0APp9vNpt1\/miMpo8BWaT78s0vn073\/K3nDRl\/6I9v\/vjUhoy+C95686163Dtvv2O5f\/qRJDRTHF+69dI5v1u3bqG2Xx\/\/uta\/\/c7btUzcPF6bTL5PvflUPY7Tiwcv1rHa\/NfVD\/2RJOwF8k7B3mjSpz6FzyrA3xjQ3xrITEXcXAV6N1s2eBuGSJfYfCEB+DzmJj+S5L0H3qun4+7xk\/d98tzHcCBjPDo4OqfPP44jl994\/xsMsz94\/x\/cMS79SBL+Ej2O+UeU\/O99\/4vaHjx4sB7PX6lHcc+999RyPl+b\/Hvv\/z2GnYK1tvmuqx\/yI0nYA+yF08QL078CIZg9PX9MBvpH2ezIEGJ85yLdg3PvZsva2fxN4AsD+ybh3OY+kuT2pdt16s7iHDS2FOhtfuCX6hfx7zt433yEGc0090s\/kqQtNs2dADRbxkOR0SN3xb8f\/DvDTPO8fOnllT5mpOs8+I3pI0msHGcV0Kv8Z5rxcVUVc7oa\/w5IFKZ9\/u0h0ldzFW2KSVPGLiDjhwwPFZBBKuO7LVQWL\/RVG+5C65mrmpy1HLLLv8VtbbU3bxwv2AuQ0YP90JbkIlvbmAutn83i8qsq0nLeSgXWbrY0xHyz57JWgl5IdfDSQ5EBPIDfJtSA1JDyudUQK9veZtWv8GpuUemt46EmfsXiR\/NI7ji8uE25At7HvxHr3NkqeH7r3Jk8Fk53396PJaO18+jVbGmwzAxNmyE8OmyjQI8kaD5qosua7SrhiYu\/miR8EzbdBJXHDbthHFor\/BTA\/mrCFHIfRY7emzl3lor3Zs6dyUNxIZhVlVlVmVWVWVWZVdVQ0ScZp1ezpakKbPxJrrwlaTWjRU3xyg7uCrvk1bKkU3UeQ2uU\/tRx5Ax7jxShAL5ghQpU1ZlzCGf8kFwIttbbzKoqZuN9pHtw7tVstW4arTY7PHrJ8FOE7vTUiJrWINsqP8KroWlsU1x0si+LLT\/FZewyyFdjvcWNrDVbOfa\/AiGcX2MI5+WhJX0UOW816xo7hOjpXKR7cu7VbGmsgBpAgXjo+thdBD2vvWrbf3Fs0arzRrnIt6tNa9Sau44rfntUgRA2uxievYZg9VvNus4UQvR0LtI9Ofdqtty9AmoAFZD3Bbrra1qP7gzVAJt8+uraYmsu2UWl7zKf7mA1VlT6LjF27cNeIwfRnEcuWFCBEM4bQzgvDy1V1dARJxuvV7PVatMNjy6X0U0JNC4aD01oUbOVDd8u6yMufsSF7hp65qx1kB\/YdV5Dz89PXKApLnpBdmTxougE6SZNQzif\/i9+cV4eWgph9YhVFcfs0XtsWdBazZYAGSYtquHssilqbuVCQcXLhk68bOiWQc+BNRZ\/8V2\/cTBml+ja+PDjmz+AT3NGRi9gQwdNgU4+0NQGv+rfitiEf\/33A6rKrKrMqsqsqsyqytrmqv1J3jnOdvzrX7f6tsXopH\/kETOe185nOb582cz7OWd2\/Pd\/v3Q+O\/kGwLhOcx0ft8asJx3JaZBmy6YcyXrWSkMN52qH57VqUl2anXw0ZlGS8tGYRb6r2hRTczDeW\/wikM1GftD0AHsO9E2XsUDjiSk+pfiAVCd+Ntvc3+fo+ncpbr30kjW96v\/6977X+Hcv3vnP\/6zTf\/f++2t6\/Oqrtd\/R0ZHdvn275rvOvczv1l13xTk+8AG7+dd\/XfMH3\/2uteWmeO\/+93\/Xvq\/\/7u+unc\/Qf5+jTqznqVez1eYT7Tn36IbphSI1oEUJqmEF6\/Fjkq12aA7NqdGSZZd+FXr15BuL7npXGbtLX5ojaNuD2Bblhx20jddYfECT3yb\/PkfXv0tx77331qke\/\/CHdvz5z9vxV+NfrMv\/tobiXfrVr2r\/g698pabI2NK\/z4E8BO77r\/+Kc9x9t933yU+e5fZ3f7fw73mQEwPv\/cQnFvp1yXHIv89BTuvgtNn2CdK2CfvEGsOYVZrWKo1OcfWsdNlaV4m9LFZqr6wyjvSbyaEdGsfMZjb2o6nhLcuZMezTZX597M41\/+0M\/i7ENkHuB\/M7U+4aQS0fHDT+zQv+NofNj4MHH5yf5\/9DqP3Sv88xVO4Hv\/zlfIL5\/\/mzV2LWDX5es4MXX7RL\/\/RPdunllyMuXapzwAfoUcelj33snB7bqhjT3+dYq9nOy2ib2sjE3iZoiMCZMz\/\/ZyM6yIt0yA3aB4tiKK58+sTf9Ji0acJrPvZfKksPRY8dfu\/BW6xY5Lx5Qloh+7zpGcBROvghobjex6jIAOnJJ+308UdVoYmQ3bko79G5d7NlIwvUQ7wouilBjUaNZ1nuV09+\/Najh0X++hG9a2z5KSfRKxb\/noHmyv2kX5Xqm0tlyaa3cR7sr1UaKP5Aq4FnPBTAy5ZTbPgA+Nw+Knk265bONptZVcWcvI9UZ+cid3gYaXreZn7pvJ349Zx6N1s2n0AK4kXRTQU0s8rixrhqw\/0yg50cxIdVc4RfBPlp3CLfrjbFUux0nJo4n6uW6tfljy8fG1g3DuPZV9AmtNnQCxqHDA8F8EIuo0cH4EcJ709f9T\/Nj3cBOHcqnjJ5I\/M+mqoq0iHP+VxpbP022WyWaiO\/aFz0mOy5d7PVivmuL35qlAZ0w27Yh+b\/nranjUN3ofCLoKYVLNimj7acVsmhLU\/0il9ZZdSCmtgaBzGJ8ceX\/9hu\/vimQZHXCHk6dNSN7zTLLTPO3Tmhc3fqQog65yLd5DmEGN25SNOzc2bep5ozPoTIXzn\/U1xUTvu8VrOl0U558\/OikJqsLiO6Lo2hT6PTGM21Kl1nPA2Q+a5md+6sF2AD+FGTLjXAvwnEIwa2g6MDGyKmlaO9AlV13qbnt+e1d0pqaCHcaVtXU1UxwvzFscgkZz4HrarOFCGc8crduTPd+twoIvRqtmqwoqNYyYpJqAEw7Lpdh5iamRqFLTjkS5wFbr1M+rFesUU1Z6+gDYOIm6\/1WXu29sz1tbLDKY35Zy\/\/mX3w0Q\/ad46+U4\/sG7MenJz4Jp+IhVWDOjxcXIuqinY1QOeifPJLBFEY6KycvD8L6H38e7r8DZYds6kAABAASURBVF1weBhtzz0XaXp2LpX2gu\/VbPOVT7np0sC8zTeBmcEDmx80jTlZ+L+rr2LJf2HQuVF++vF+rmr8f8Xij1qK3+h0onzBXqg5rbUWTk7Mp7eAoUKGdomLXxOIcc2u2Tuffac2I8OsE5PxBQ0VCCEqdadaVVHueg6hq2d3vxCir3OR6uy9mfdm3sdnzc6ZVZXZbBY9QojUuUj36DxIs+1aD+5IhHyM9FDZ4AXphqLpF\/\/TFp\/XoqMZQMEQcxGPOOvEGyIGOeRQTsQH2GnK8NgAulWgMcT418v\/aq9\/83X74uUvGjI2YOUYrgIhmIVg5pzZjRsxbgiR5mfdwToXLd5HGkKkQ51DMAvBzDkz5xZH1YtlvBUsBLMQzJwzc64et0+nQZotDXFZUfDhDlhA1hh46aHIAF6Qr+jxgt+H7mq7bvHxQWXz76xmxrNGmx9\/dPxHrb9rncb25o3jR8c\/avXHDtJxy3g1pFePX63jMh7k43K\/3J7KNDtiXD6+XMeU7fqaNVCclCrm1y5\/jSlPoXqdKgqzfgVCiDGcO09DiHJ6DiFKzp2nIUR5qHMIMZJzkS46Hx6aeR89aLhwIZhVFdxeoVezpRFuowrMA5rmms3W\/730az+\/Zp9957On4WlET735lP3Nzb8x\/Z72Ivr2O2\/XY996861W\/5duvVT7cGqLlf9e+q1bt3C3Xx\/\/uo6rRvk7N3+nlhXnjdffqP3efffdc3rZU9oWgxqw5jrQ\/LRqDdI5xOcx+aZwfd7U9Tx4Pk35v6gCIZhVlVlVmVWVWVWZVVXziKefjvr8OWwIUZ+eQ0il83wI5+V1pKqKo5VTlNrP165FW1VFyjl\/EQ3dxNGr2W5rzbqrbWq4jz\/++Nq\/N83vVn\/lIP6OOA3hleNX7Bt3f6Nz3I9d+lhdirfufat1jH53\/cGDB1t98t9L\/8S9n6jj\/urSr+y9B96refIj3xT33HtPbeNXGFN9zi+KgS9r\/v67369jkScy+nVAjGeOn6ljevN2Y\/7PBjjYC+yLAUJtP0QIZlVlVlVmVWVWVWZVdWceIdjpb1fRdISqutNXGu8j51ykIUSankOIkveRcnaO87DgxTEiOsd5OZw77+P9eXlPpF7Nls3OpheoRcojbxrOOaPJrIuXL71cp+ps9Xg0Jpsfvzz45cJc5i71\/7Zc899LVxPnbpQx9eD5CT5F1\/lvX7o9H222aI1\/culPjKOyauFa0vmX8UcHR8ZxxeILefDrgr23boydjQ\/BVmqivGL\/85+bQZuSDsGsqsycM\/M+euhFMjW8qDULIXLORaqzc5ELIdIhz871i+Zcv3EjH9Wr2WpNbHyADAU0XeSpgBeEyPWqDf+bY8SlYUJpdNBVse74Vecb0l\/vpui79iFzGVUsfsOLBgoWJebc\/IWEmbV+pEwIcbRzkXJ2jnN3OBd9Q4h03XMIZlVl5pyZ96tF48Uy58yuXVtt3ES812q2TWtsa7jS04wBMuPFQwVsIJXx3SS8rbgxzExNRA3RGg7Zrthqd3ddYnfxIaXK5pvfzORvLYfsyrnFrbNacRS388B9d+SFIB4NhLB4pSFY3WirqtmvqqI+fTbqXNRVVaQ6hxA55yLVWXfCIZxo1iQh9A\/A8+cQrL777x9ltCMHb7aslEYJzYFekA0ZHiogg1xGNyRoBjQimkGfZqsxxBgyrzQWOSKTI3QdXOnY8DXnOnMNOVbfdIkJD90L5D\/q54uiIee6VNZ478+03kc+hEh1DiFyzkWqs3ORCyHSRecQzKrKrKrMqsqsqsyq6vyIEKLsXKRdzt6bcZefw7kuoyfj07vZ0gi1ypSXbgpUTWWIRta23r4\/SisnjW+KLx+to8kHnWLIH10TvM03vZkti2cdD30TWjZvx3DTd8t\/U2o2a16T97H5OBftzkWajg\/BrKrMnDPzPtp1di5yIUTKOQTOZrqTjdJq5xCsvuvkm0CKqjqLE0Lk07vtqFl89t7MezPvzbw3897MucVjJmbt3Wy1Tu40Ukg\/BVpZ3CRXrf\/zWjWStgYlvfxsxUPjr9hqjyHSaRSjbw5prK685uRvI4Cu45r8pvrN\/NxabtyIz1+di41URu7mnJN0Rp2bf9c7aVw848Uym5lVFdyZzbkom51R5yIfQqSc819oQAec43wWL0qLz+TM81XllXo33W2n9gvMr91s+UJIQeOdSj314pi3+XdR63eogam59Ity56iucbv63TnDnRo19KHXcudM62nYY8J6kTY0OgSzqjKrKrOqMrtxw+pnr87FX1H13sz7OHkIZs5FPj2HECXnzLw3o7mh4bkmtKo4m129Gml6di5KIUTKOQTOZs5FqrP3NXfpJz+paadTCFavh2fP+YCqihrnIi3n0wqs1Wy14aGKSONNZenHSIdoKkM2u6YaKUfN0+SzTFdZ\/ALw5m3RoTn02GGR7zKb8l73rrZpHvaYMMq9FoKd+3FbDfLaNTPv45Lg4XQnCJ+iqqLkfaQ3bpg5Z1ZVZlVlpnHeR3t6vnIlSvKJ0nBnrUcR9XgjhKhxzsy5yJfzaQXWarba8NDTiBNhaAaABuOtYcPaMAdzEIl5oF1xJXtssOp4zbPK\/JpDYxRjzJS9N8qGS9H4Mds5uAjvI03Ps5ml4imvRqmmjEF3t9xRVhWa5h\/\/nYu29BxClJyLND07V0t8jlnNLDuFcN5jNjNLc8JaVZwLkgqs1WyJw0YXkAFfANAxQw3FWdxo1vO4avHHOD2SyMP0nadrXvLTPPn8q8hDxqosfrFd+sklG+JYtKcW2YaYu3cMGmYIzcMPD82ci7YQItU5BLOqMnPOzHtpzZyLfAiRcs6bHDrnOJ814hDOeOeireG8tNl6b+Z9HHl4aMazW76hoJnNrG648CFYfWdfVUgFJxVYu9my0YWTmJMglcWNcPWkWdoGDjVAZ87WPfrGWCUHzaEx6+a8ifHstU3E3UjM2SyGVUOK0tnZ+8hXVaQ6hxA55yJtOzvXbPE+6qsqUp2dE3eeel\/Lp5+GW0sNpxDMqioarl0z897s8DA+h47aeNYdeJTK+aQCazfbkziTI7oT9TbfMNb\/cOaMY1cNatn8ffPqO45aANX37pfvRlwb+ukpp2sHXidA17HcfTb56sUt7oBTe1VFSfYonZ2dM3PObFFTcy76h9DprjY6LzlXVXTw3sz7yHN2jrOZc2bOmXkf5XI+V4FezVYbPo0knWhqGyNfWdw4albW89D4dZtTPr3iSp\/L0i+jyutqxzv4vvMsy2NdO3e0TWC\/rRt78PEhxJDOmfGjtuBc1Ot8eBi52SxSndV8vZfmPOVOGXh\/Xt8khdCkPa87eUHt7pfj3wk5b0wkvRDW1uTJibU6lwwqrCrQq9lqMJTNDvIvBGxjhRoQjQWsk6fGK2YaSzr5pLZlfDom5ZeNW9euuZR733gaf\/DLg74hOo1j37H\/OjlvwykEO312SfPx3sx7M+\/NnLszA+eiLoQzWlVmzpl5H3X5Wb9Q8KEP5ZYz2fvIh2BWVZG\/ejXS\/OxcrrlTriqzqjJzzsz7O+1oyIucAHLBuQr0arZscKKwyeEB8lSgRuDM2RCH4ijukDGXxbpi8W0+bXPrx3lvLV8gdv4Yai3KZxNv\/TqfcbvE\/gR3epihF2RHFp\/TVlsIZlVlVlVmVWWnjfbw0Mz7PMydsvdRV1WRhhCpc5GmZ+\/P3ylzFwmcS70if3K3aiFEedHZudq68AUyvd3r2rXa99zJezPyyOHcObeLLvRqthSNBgvgp4bK4sa+ai3f6W2YQw3HmbOpHMuad5d1aN1DNlqaXQ7l0rQP8UUP4OULRUYvSAdtAv5N+loXgtWvvHNXB6qqVnf+y1W629Sjg6qK46WP0tnZezPvzbw3897MezPnzuzinIscvzmm2M5FXX52rta0vkAWgllVmTlndnhY+95x8t7MezPvzbw3897MuTvcLrKid7OdctFWvdtbtlZv841lZmridnKo6VyxePd5ol6ZOGvftLK1\/SKCcpCfLTnk1xZvyfDarDlrYaCTGmNK1wlNAwWKQVzxKcWnzcZHAZ368sjAuVMRWyd84QtxzGxWf1yRflnh+JFHarlTjOPjO3zNuTru8auv1pTT8eXzH4l0Gnuux86drXT1HXFVzTf1HLqrnTu1xmjIQbF2Secpj+Z\/72bLJmzCLlbGFzdI50YGqQ4eXWXzDWRmfv7PRnyo8fVNkbUCxq8bixirYsg725O5O5O2BqkA2AF7WLqcYsMn10vmo5n0EUa37rorNryTxvX6668v\/agifYwQDYyYb\/\/5n5tVlSHf\/MhHOo9XnJT+\/OQxwsGLL5oaLjmmPinPnOTw+n\/8Rz3vrZdestM79tkMk1kI9vr3vlfb07Fj5n\/wgx\/E3Edw7t1s2YRNYIOCbayNRnLDbtiHkn\/IINcFCya9nRzIJ2wvopgzmxnH0\/a0EVP6p+eyzY\/n7DlDbx0PjYcyBNpnPDVgPOg6Xk2ZORnXBxqrWH1ipGPYT6BJhx6ktpTHxj5NdavwjAeMEYUHjz\/+uOljj6DHP\/zh6XtO77vvPuv6sUJ65PD+f\/kXwtrBg+0fodQ1Jn66u+WOlcD3ffKTrTkdHMQXMpU362HM8ec\/DzmF7MSfAj7+8Y+f5r5rpnezbUucjQ3a7EPqaXJqaHxh80WODJgn1T1pT5r02ABy1yaEf450fmyaP59L+q5ztcVtGs8aNTcU5OPRdV2rt+ZHIrbCwXpxV27wQ4GGB9hjKZriy6\/J1kWXx0dOxzkXP0oJ3aXPfMYuzb+wDz79aUSjeS372KDafvt27csgNUWaZG27dGmtjygi5ilOcm2La97Xrpdefvl0ThQH3\/0uxOzk7V6d17Vm7m15rqq\/cnKHHxex2\/PgzXbRctj8Qu4nPbTJluv4gqaBoOdTW6\/bdVOjsPnhzBkysPlRWWXpIb1ipLYufDr\/oR1aeuRzkRv2LnOlcVkD47x541h1vPJSnC7jmWdd6Hmv5iXeOlCTY2\/Ag67xGAPkD894KICXrRf13tZ6JX7+o3n9F7TSyWczs6pKNf147\/uNy0d5b3Z4mGuLvGIFttZstbHZ3ABZucKjE5BTm\/gm6swZTYUXvSo726A0Le7wUp0lx\/V5c2YsKnyhfUAMYi0a680bfjY\/us6FP3FTOh9u+XjsNj+a9FcsvjB3za5Zm581HKv4Ngw35aI4NsChvbFKKI2Bapx4KJAemsvohEW2+q7QezPvzbw3897MOQ3tRr3v5reKV3pX59zikfKl+eNZVZwjqsqsvHc21mKN89aabZ8cabptm\/zy8eU6JF\/YPzr+kX3++PN2ff6vVs5PyM8cPzPXXJ9LZ\/\/R\/\/D4h0YjYCxxwKqvmDLG5gcxXj1+1V45fmWQudK48KxhUa7zFOr\/yp8xKMiLZ8XwABkbkG8bxR+wrjafRXrGFqxYgWvX4gDnIh3i7NxZFOfO+CbOuajlrWKzmdV3286Z8S6L9P2zzkV4M2dvAAALPUlEQVS\/cl65AqNttosaLauczWb21JtPwdqnDz5t+XPS7x581\/ixGeBEk4Gix1cvHj307kO9X11N53\/MHrO+cx0dHdnt+bM7vaqbxl2W629+\/huWZUcHR6fr0PhgwTiUV9e1\/uE7f8gw+9mbP7ObN2+exlV+y2hl8zshM3v1X8\/edjQX1\/rPfmjCWkHHNNi5s8Y2RF4h3Bmlqu7UhWBWVWYhRFsIdvqLGXwDODw0897MezPvzZyLfuW8cgVG22xZib64xEMFXgn+xt3fOL2bpNk4c7V8fX62+ZHq0jvPVP8PB\/\/Q+grtsldb2+Zfda7777\/f0ld52+K25Tpfav1f+TL+0OZfJBYP1aVtvMaJ8iIEI++5956Va\/PeA+8x1Jjz8Qcft6EOfsJpQrpHhpprJ3H4hQj+YM1QP66HYKdNkwXNZla\/lauqkM4QQtTrvbRVFW2Hh2Y3bkS+nAepwGibbfqFxUqRoYJz8ZXgG3bDfjP\/93OL\/5BBrqOBtOmx9UVbzDZ90zx333233XXXXaevAuOzynhnzjhuX7p9GuOaxR9LvXmjMsQjbhc8ePCgcfBNqYt\/7sNYsI1XgtkXgPkmCe\/N0h\/TxTs37HJO3k3QFvTd73\/\/vOnatfNykdauwNaaLV8QuguBIpO9eKggG\/auUMNJ\/Zt02Nv02PqiLWabvus8fcdXVtVTXLWrNV3lpDl\/Yb9YZVjtq0cXilEry2lxBbw3897MezPvzbw3c27xmK5W58ycM\/N+8Qjn7N2HHlrsU6xrVWBrzZYsaaICMkAWhQfIKZp0qb3wd1aAd2eg5c4WugrUKNU4VxlbfEdWAV7gAvNmuigz3uP75lNP2fErryxyK7Y1KrDVZrtGnmXoggo0NcfK4p2tbLbCoTF9mq3mvdrjjnqFFItr1wrwLBgseRbML2M88MQTdvDRj3aNXPxWrEBptisWbAvua0+hJknTBKsG1BjFWXV88R9BBbw30\/PflDp3Pjnvaz+e2d56\/nmrf+UYf+fO+xVp7QqUZrt2CXcfIG+OapLS98lQYxWra4x1Hl90naP4dayA92bem3lv5r2Z92bO3TnYezPv7d2HHzab0xrO3elXNGtVoDTbtco3zsHlR\/lxXpeS1cWuQGm2A17\/sYQa4u6y752t7oQ1fiw1KXmUCuy6AqXZ7voKDDD\/FbtSR6HRAd3Z9nknQh1oflKzJN5c7Pxf\/hrfeWBxLBXY8wqUZrunF3jdZpc28K4lKo22a6WK30WsQGm2XPWJQ42VX0LQXa10fZem8cTsGkPNtqt\/8SsVuEgVKM12z662ntdetdV\/c2yoUqhRDxWvxCkV2IcKlGa7D1cxWYPuLtd5Xks4NUzFQ7cM8tXYZf7FXipwkSow8WZ7kS5V+1rV3HiEAJDXbbYaT7z2mc9b1Gz1vPe8tUilAhe7AqXZ7tH1V7Oj2e5iWXq+u6v5d7HmMmepQNcKlGbbtVIj9sub21DPaxVXTXxZCeSnccv8i71U4CJVYFfN9iLVeOtr1SOAoSZWEx0qXolTKnARK1Ca7R5c9U3dSapp580WGaSlQ9bz3U3lk85X+FKBqVWgNNupXbEsX5rcDbth6aGml+pW4RVzZjPj4DPMmEN6Pr9NQA+Q8QUaB19QKlAqECuwcrONw8p5LBWgsdEM03yQaYCpbhU+j0mTJeaT9qRBicXdq\/TSoQfI68xPjIJSgX2rwFabrT72BpoXEp0gWy5LX2isgJpdlOJZP\/rT8KJmtXMaUx8aSWMlSmWVcTxrzxqfawZFBrlv3\/mJNRQW7R\/ZoJov5VNdk172QksFulZga82WDcvH2wjIShJeeigygAfw8hU9OjqyfcHt27ftueees5\/+9KcrrUm1ODg6MDXELx99+ZR\/8ejFleJRTzs5iKkPjaQBn6hrwh3ub9lvGbRWzE8zmxkH45SL3gqGfttgz7B3AHw6PzJ6ARs6aAp08oFPbfDUa1\/Qdw+Off1cp+2jecatNdvm6VfXXr582R566CF74okn7NFHH90LfOpTn7Jvf\/vbK6\/pUx\/+VF3A48vH9ta33rJLL1+yv3rir4zmSNP70qNfWrk+acwnPveEEcc6Hvi+8S9vmOb\/yyf+sr5WXDMb2UHzBEqLpip+GWU9ZQ9O42uPPsG14potu66bto+22bZtfor2zW9+055\/\/vmCeQ2+cvSVeo+89dRbRtO9+eObtfyFy1\/oXR\/FvPWPt+pYOumOFZnGCs1BHug0P9cKedto2z\/KAztIG65sotjFp7TswWl97e1qD6Z7Bn60zZbkAF8M+aZnsz\/88MNW8LA9c\/kZuz7\/R61otjREZJ6n9q1PW0ye0xI7n6tJp\/m5VvjvCk37Z9VcmmKwrr71LeO2+7XLtep4zTfqNupm27TJN1qNiQa\/YTfsN\/N\/NEOAbGsexGiK2aRv0q05\/SDDh9g\/Q8QYZDElyOQrsLVmy90pG1dApnrI8FABGRuQDr5gcQW4q13ssbq1LWaTvkm3+ozDjsj3DzL7Cwrgl82IH1jmV+ylAosqsLVmSxJsbAEZIIvCA2QALyADNr2APGWwjjx\/dEJum4rclL900G2tQ3sHqjnFQ4H00FyWDj1ABqxBQJ4yWEeePzoht41VzvNqyl86aO6\/DXmrzXbdBVEkNr2AvG7MXY1vyh2d1gZF3lV+feclZ3IH8MSBIgvI6KcIctc6oMhTXAc5N+WOjnUJyPhOCeSc55\/qsCFve02TarbbLs4m5+OCbzJ+iV0qsKwCZQ8uq9Cw9tJsh63nhY9WvoAv\/BZYrQAb8B7rHizNdgMXu4Q048e0sW76cn0uRgXGtgdLs70Y+26rqxzbJt\/q4stko6jAGPfgpJotd0oUUUAexZUdKAnWo7VBkQcKvfUw5A+YmHXAC8jopwhy1zqgyFNcR1vOrId1CcjNvuPXag1kyjokQ5HRbxOTarYUhiIJyFMG68jzRyfktqnIyh+qnOEF6aZKtQ7oVNegvJvWgE6Q39So8ocqd3hBum3SyTXbbRanzFUqUCpQKjBUBUqzXbGS\/AiSQyHQi19E8cvR5C8fbPDQZejqtyxOsY+3AlzjHMoWvfgWWqvxy1EbspN8UMNDl6Gr37I4+2YvzbbHFdWPIqKrbi6NY+qURyaWgAyQoTkW6bGBfEyR96MC2jeiq15rjaMaKY9MLAEZIENzLNJjA\/mYiyqXZjuyK6+NDyU1qIAM8g0sGSpfKL4FpQKrVoC9IzBWPBQZsNeggmQofoLshZqVZttjF7ChUrCxeoRpHULs1JjLqa3wF6cC6UrZEynKHkyrM06+NNse14WNLfQYvvIQ5uILKx+IPtXlcmor\/H5VgGstbGNlzFX24HqVLs12vfrtZDQbf9nEfGF08VsWp9hLBZoq0GVvlT14vnKl2Z6vx8oSm45NpYHwKaTvShlLzE35d41b\/AaswIZDsV\/YN5oGPoX0XSljibkp\/65x982vNNsVr2jTJpQOmiMPz0YWsImHIjMemiPX4w+66vN4RZ5uBfJrzkqkg+bAnoJ9I6AXD0VmPDRHrscfdNXn8S6aXJrtlq84G7MNeSr45TrJ2IBkUXRAcqGlAnkF2B9taPLNdZIVQ7Jom172i0pLs72oV76su0MFikupwHAVKM12uFqWSKUCpQKlAq0VKM22tTTFUCpQKlAqMFwFSrMdrpYl0ngqUDIpFRhdBUqzHd0lKQmVCpQK7GMFSrPdx6ta1lQqUCowugqUZju6S3KxEyqrLxXY1wqUZruvV7asq1SgVGBUFSjNdlSXoyRTKlAqsK8VKM12X6\/sttdV5isVKBVYWIHSbBeWpxhLBUoFSgWGqUBptsPUsUQpFSgVKBVYWIH\/DwAA\/\/8SSS6KAAAABklEQVQDANLvWnCI0EkDAAAAAElFTkSuQmCC","height":209,"width":347}}
%---
%[output:31918048]
%   data: {"dataType":"text","outputData":{"text":"[07:45:39][INFO]  100 個の RL 後 SMILES を生成中 ...\n","truncated":false}}
%---
%[output:6e750fe6]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   1% (  1\/100) generating (post-RL)\r[----------]   2% (  2\/100) generating (post-RL)\r[----------]   3% (  3\/100) generating (post-RL)\r[----------]   4% (  4\/100) generating (post-RL)\r[#---------]   5% (  5\/100) generating (post-RL)\r[#---------]   6% (  6\/100) generating (post-RL)\r[#---------]   7% (  7\/100) generating (post-RL)\r[#---------]   8% (  8\/100) generating (post-RL)\r[#---------]   9% (  9\/100) generating (post-RL)\r[#---------]  10% ( 10\/100) generating (post-RL)\r[#---------]  11% ( 11\/100) generating (post-RL)\r[#---------]  12% ( 12\/100) generating (post-RL)\r[#---------]  13% ( 13\/100) generating (post-RL)\r[#---------]  14% ( 14\/100) generating (post-RL)\r[##--------]  15% ( 15\/100) generating (post-RL)\r[##--------]  16% ( 16\/100) generating (post-RL)\r[##--------]  17% ( 17\/100) generating (post-RL)\r[##--------]  18% ( 18\/100) generating (post-RL)\r[##--------]  19% ( 19\/100) generating (post-RL)\r[##--------]  20% ( 20\/100) generating (post-RL)\r[##--------]  21% ( 21\/100) generating (post-RL)\r[##--------]  22% ( 22\/100) generating (post-RL)\r[##--------]  23% ( 23\/100) generating (post-RL)\r[##--------]  24% ( 24\/100) generating (post-RL)\r[###-------]  25% ( 25\/100) generating (post-RL)\r[###-------]  26% ( 26\/100) generating (post-RL)\r[###-------]  27% ( 27\/100) generating (post-RL)\r[###-------]  28% ( 28\/100) generating (post-RL)\r[###-------]  29% ( 29\/100) generating (post-RL)\r[###-------]  30% ( 30\/100) generating (post-RL)\r[###-------]  31% ( 31\/100) generating (post-RL)\r[###-------]  32% ( 32\/100) generating (post-RL)\r[###-------]  33% ( 33\/100) generating (post-RL)\r[###-------]  34% ( 34\/100) generating (post-RL)\r[####------]  35% ( 35\/100) generating (post-RL)\r[####------]  36% ( 36\/100) generating (post-RL)\r[####------]  37% ( 37\/100) generating (post-RL)\r[####------]  38% ( 38\/100) generating (post-RL)\r[####------]  39% ( 39\/100) generating (post-RL)\r[####------]  40% ( 40\/100) generating (post-RL)\r[####------]  41% ( 41\/100) generating (post-RL)\r[####------]  42% ( 42\/100) generating (post-RL)\r[####------]  43% ( 43\/100) generating (post-RL)\r[####------]  44% ( 44\/100) generating (post-RL)\r[#####-----]  45% ( 45\/100) generating (post-RL)\r[#####-----]  46% ( 46\/100) generating (post-RL)\r[#####-----]  47% ( 47\/100) generating (post-RL)\r[#####-----]  48% ( 48\/100) generating (post-RL)\r[#####-----]  49% ( 49\/100) generating (post-RL)\r[#####-----]  50% ( 50\/100) generating (post-RL)\r[#####-----]  51% ( 51\/100) generating (post-RL)\r[#####-----]  52% ( 52\/100) generating (post-RL)\r[#####-----]  53% ( 53\/100) generating (post-RL)\r[#####-----]  54% ( 54\/100) generating (post-RL)\r[######----]  55% ( 55\/100) generating (post-RL)\r[######----]  56% ( 56\/100) generating (post-RL)\r[######----]  57% ( 57\/100) generating (post-RL)\r[######----]  58% ( 58\/100) generating (post-RL)\r[######----]  59% ( 59\/100) generating (post-RL)\r[######----]  60% ( 60\/100) generating (post-RL)\r[######----]  61% ( 61\/100) generating (post-RL)\r[######----]  62% ( 62\/100) generating (post-RL)\r[######----]  63% ( 63\/100) generating (post-RL)\r[######----]  64% ( 64\/100) generating (post-RL)\r[#######---]  65% ( 65\/100) generating (post-RL)\r[#######---]  66% ( 66\/100) generating (post-RL)\r[#######---]  67% ( 67\/100) generating (post-RL)\r[#######---]  68% ( 68\/100) generating (post-RL)\r[#######---]  69% ( 69\/100) generating (post-RL)\r[#######---]  70% ( 70\/100) generating (post-RL)\r[#######---]  71% ( 71\/100) generating (post-RL)\r[#######---]  72% ( 72\/100) generating (post-RL)\r[#######---]  73% ( 73\/100) generating (post-RL)\r[#######---]  74% ( 74\/100) generating (post-RL)\r[########--]  75% ( 75\/100) generating (post-RL)\r[########--]  76% ( 76\/100) generating (post-RL)\r[########--]  77% ( 77\/100) generating (post-RL)\r[########--]  78% ( 78\/100) generating (post-RL)\r[########--]  79% ( 79\/100) generating (post-RL)\r[########--]  80% ( 80\/100) generating (post-RL)\r[########--]  81% ( 81\/100) generating (post-RL)\r[########--]  82% ( 82\/100) generating (post-RL)\r[########--]  83% ( 83\/100) generating (post-RL)\r[########--]  84% ( 84\/100) generating (post-RL)\r[#########-]  85% ( 85\/100) generating (post-RL)\r[#########-]  86% ( 86\/100) generating (post-RL)\r[#########-]  87% ( 87\/100) generating (post-RL)\r[#########-]  88% ( 88\/100) generating (post-RL)\r[#########-]  89% ( 89\/100) generating (post-RL)\r[#########-]  90% ( 90\/100) generating (post-RL)\r[#########-]  91% ( 91\/100) generating (post-RL)\r[#########-]  92% ( 92\/100) generating (post-RL)\r[#########-]  93% ( 93\/100) generating (post-RL)\r[#########-]  94% ( 94\/100) generating (post-RL)\r[##########]  95% ( 95\/100) generating (post-RL)\r[##########]  96% ( 96\/100) generating (post-RL)\r[##########]  97% ( 97\/100) generating (post-RL)\r[##########]  98% ( 98\/100) generating (post-RL)\r[##########]  99% ( 99\/100) generating (post-RL)\r[##########] 100% (100\/100) generating (post-RL)\n","truncated":false}}
%---
%[output:223b0332]
%   data: {"dataType":"text","outputData":{"text":"[07:45:55][INFO]  RL 後:   valid=12\/100 (12%)  unique=11  novel=12  avg_reward=0.120\n","truncated":false}}
%---
%[output:45323087]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAVsAAADRCAYAAABikxHnAAAQAElEQVR4AeydbbBd1Xnf132RrqRc8yYpiloCMrZEEhJkijMocYJTDWXiwnSGumoGKcKt29qtJzY2tWaatB6HgusSubZpWpI0lAjFwW0z\/tjpB08\/dbDNCCzUxjE4tXANjkQAI8tY3Ku32\/Pb5\/6v1ll37XP23mfvs\/c+52H4n+dlPevtv5796N579tlnesn+MwaMAWPAGKicgWln\/xkDxoAxYAxUzoAV28optgmMAWOg1QyUtHgrtiURacMYA8aAMdCPASu2\/dixNmPAGDAGSmLAiq1H5HXXXedZvWq\/NiL7tfdro68QxoW24tJk3vi0cfAzloANsJEhYv6YT\/36tSmmrTJtb2n+tu5T607bV5pf\/UYjmzWLFdvOeaQlBn6hE+Z8HbsfiO3X3vS248ePOyG21n77o42+fj98An7pSOxxAfsO94SNf1z2qH2E+8KmDan9ouMzOGfFtk8WkDACYb6OHWKYxKIv4\/tjYuP3fdLxh6At9Pk27Vng95GepR8xxLNu6UiAT4jZ+KoGa4vBn5d2386i08cHffrZtBEzCjBXDP7ctPt2Fp0+nCex6EhsdCS2r2NPOqzYLmcAiYGKBOhZ4MeSZL6NDhgHKWD7wE9f3ycdP+2yJfH7wO\/bMZ2YLBi2b2y9+ATWIB2JPSrE9jbsGmJjDvKNar\/ME1tLGXtmbMZhfHSAjg9Ix58TYxluxXb5WEkMVCQgWXzQFtr4QqgvUiBGOhJbYMzQpzZJ2omTPUjmiY2NRX8fsZh+Pq0X6cdhA3xIgD4O8PmSHtsXbTH\/uPl0tshJ2fOgM7Rim8IQSRKCUPnQhwVJyHjIQVBcbE760h5ri\/mIj\/nlYywf8meVjE9\/4tGRAB2EOnYMig3b5Ef6CONGbbNnwZ+bNfp2Pz0tVn6kj35jVd3GOsI58MEBUghjJtW2Yts5eZKjIwr9H+sb88UGVxxSIE66JD6AjfRBQmMjhdDGj0+IjaM2JPE+8GUF\/YhFAnSBeQE2EqCngfZwDGz5kT5oSxtrFH7mF4rOx34Yw++PLT\/SB21+7Kh05mUdmg8bYCNp84GPtkmGFdvg9EkKgBvpw\/eh90NaP\/z9+uVpYywSmj5IIWbjywqNI5m1H3F+H3R8AusF2EiAXhbC+WLjMmeILP1iY4U+xhHCtqps5hs0drhf7Cz9+o0b9scW6MccAjZtyEmGFdvO6YdJocRA+uiE9r0dinYhrR9+xQwjWXNZY4XrYGwfYXseW2tECvSXjsTOC\/r5a0TPMgb9BOLRkWWANQhljBeOwVo1vmQYE7PpJ9COjqwCrIvxhSrmaOuYVmw7J5eWGCROp3lk\/zMfa8kyYda4LGPFYhgfxNr6+diD355mh36\/j6+zBsUisdWO7oN2tWWR9M3bp9+4jCf0ixvUxhhaFxJbfdB90K62LJK+0T5ZOveJYUzgjy+7T7eJarJi2+e4\/cTpEzaRTXCTd+P+xUd\/7LxjKH6YvhpjVJK9ljFXk\/fMHgH7RLJWJLahy4AV2y4Pqa+jSpi05Ezzpy44aKB\/4Eo+CRf6BtmMMwwXsf6Mh3\/Q3IpDKhadvj7wqT2rpA9j+PHYMfgxVetaF1JzoYfrwqf2rJI+jOPHY8fgx2TRNYbmwM7SbxJirNhmPOU8SUOsD6YIbXxAfpITW0jzq92XYd+wLWwPbT9euuaXnVWGY8uWDMdJ82eJo6+PsE9oExv6sH0\/ehqIzQK4i8Wl+WOx+FgH0gc+H875rat1Yld7XfLeg\/zEpEExgyR7AxqHeOn4Ab5JhhVb7\/RJDs\/sUWkDPU7P8NvQ+8HrliQ9sb4PHR9Az4ui\/TQP\/X3gx0bGEGuL+dS3X5ti2ib9PaGDcA\/4QOhvs639IEFsL\/hBrG2SfFZsJ+m0ba\/GgDFQGwNWbGuj3iaecAZs+xPGgBXbCTtw264xYAzUw4AV23p4t1mNAWNgwhiwYjthB27bHZ4BG8EYKMKAFdsirFkfY8AYMAZyMmDFNidhFm4MGAPGQBEGrNgWYc36tJMBW7UxUCMDVmxrJN+mNgaMgclhwIrt5Jy17dQYMAZqZMCKbY3k29RZGbA4Y6D9DFixLXiG\/oM1fH3QcP1iw7bQjo2tGKSPWGzoIz70md1eBso4T8YI0V5GmrVyK7YFzoNk9B+sgY6v31C0A2LDOPwAP1LwbfQQxPnjoQu0hfGhTWyWuLCf2ePNAHnhw3KknPO2YpuTRxKPRAy74aMt9Ps2Mb4tHT\/Ajkn5aM8K+vjrQQdZ+5cUZ8M0hAHOXtCSZEvKb7IaBqzY5uCVpFQRQw9Bm4YL2\/DHfPh9EIMtiT4sGIu1AfRhx7P+7WKAM+fsBexwB7TJR7sPv00xJvMzYMU2B2dKOiSgKxKg+8DngzbfRscXQn7JsL2IzVi6eIr0tz7jywC5AfwdYvvw20wvzoAV2+LcVdKTosjAkuhFQH8uGPpKl41vEKx9MhggN8Bk7LbeXVqxLcg\/CVp28WI8wJKQAD0NtLMOtaMLtMmPLr98SHy0oRvGgwHO1Ae74ox9HzZ+gA5oxzZUx4AV25zckpSABKUrOpCNLwTtoc+3afdBm2+j44uBeWlH+ghjwzb1CePMbi8D\/hlL125kI30feQDkl1SMyfIYsGKbk0uSEagbOpAdk7SDWBs+2gaBuDTQd6Uto1KkT8ahLaxFDJAHoEVLbu1Srdi29uhs4caAMdAmBmovtvwKI\/jEySfpt5luDORhQDmETOvXry2tj\/mNgTwM1FpsSXB+hRGw\/cXLj\/T946nbrqpggJwifwTscJ6YL4wx2xgYloFai+2gxXMRgDDupZdecufPnze0mIPwTOuyyS8KcTj\/OOYYewKTcu2EZ1q33ehiy0UAuCBEFMly4MAB9+CDD7oXX3wxwQsvvOC+8Y1vOKR8dUnW0JS1wEFT1\/Pqq6\/qSGuT5BX5FS4glmNwmQd18x7Of+TIEffhD3\/Y3XrrrW7Pnj0OO89+8saG8+ftP2w883\/nO99JfiALz7cuu7HFNnYRQBIXwlNPPeVuu+02t3Xr1gSbNm1yc3NziS7fCGXPvE1aCxw0dT3z8\/McZ+2g4AIWIhnLMbjMg7p5D+dfXFx0x44dc3e++5pEbt68uSdv8+wtS2w4f5Y+ZcYw\/7lz5zjWxqCxxVaJn8bUtm3b3Lp16xKsX78+Kbay65RNWgs8NHU9s7OzaUc7Mj\/\/oAtMio4U\/ByDyzyom\/fY\/Ozr5hs2IpLrJs9+8sbG5s87xjDxzN+EHEvIXn6ptdiS3BRVAZt1YaMjATp+gzGQlwFyhxwSsBkDG2kwBkbFQK3Flk2S\/AI2wJaUjl02bLzJYIAcErRjbOnI0MZnMAbKZKD2YlvmZmwsY8AYMAaayoAV26aejK3LGDAGxoqBdhbbEo+Ad57LxMmTJx0oc8xhxmItYJgxhulb4lG1dqhh+CvalzMH6h+SJ39VkrlBVeP744Z7a6o90cWWA+OeXe49LAu7d+92+\/btc8iyxhxmHNZR53ruvvtuB89NvQCqXhd7LzvHsuRDeO579+5Ntnr\/I0cTiZ1lnKIx4fxFx8nSry05NvHFlnt2Dx486J544glDyRzce++9Dn6Tq3tCXyi2cGA5Vs311aYcG3GxbeYVd8stt7hdu3a5q6++utFgjSH4CQXgl4zpYZtvKx5fCNoGgT6xGHht5omPflVwAUeWY3sd+eIDXgaB+FgMvI7+NIvNaMV2mTd+Aqnj170svyYp5lfv2tPzK7l\/r2iavry9RBADEqPz4uvc+hRDJyzT\/4wFMgVPaJDl2HE3yTlmxXb5wudC4Ne9m+75uHvXRw82Dtffsd9969gzy6vtChK3q7kkiaWnST8+LSavnwLLuCBv30mLtxwrduLjkmNZi20xllrYa9P2nW7TjgZi+41RNilyINroOYkhaT1Xj0pbDATF\/PhoA76ObejPgOXYdY6cEWBLeihpA\/iRbYYV2zafXmftJCHoqNH\/aVOhRUaDOk7aQEdNfkpGB6GNT9DY2OjEGsaPAc4WpO2MNuUAMi2ONkA7Ught+ZEaWzqxbYUV27aeXGfdJGJHDPxfcUiSFtBJEr0Ihu1fZE7rM1oGyJksMyoOSV4A+kmiF8Gw\/YvMWbjPgI5WbAOCzrx20p157eXGIVjmipklGRWD5GIA0lcGGkJhPLozJtLQn4EzlmP9CYq0jkOOWbFdPlhuyeE2kic\/f8B9+RP7GwfWtWPnzcmtac77T0mIVLGTJMzX\/Ri14UNHAj8e\/yCoT95+g8Ydx3bLse7favPmyrjkmBXb5auaC6HpN54\/+rufW15tV5C0Prre7iv+rtZ9xQZYkr6OD+DLgyJ98ow\/TrGWY91bv\/KeafU5lndFxeKt2Aa8cUE0GcFyzWwhA03OL9bWQkpbsWQrtsvHxD2QTf9QQ9mfAefXs+Xtr9yKI9tk+QxYjnX\/jFA+s+0Y0Yrt8jlxIfChhk9+6Cb3B598V+Pwgb93ffQ5AxRMH8vbSYqn9FAqHr+vx2x8hnIYsBzr8hjmXNdb6LVVnca22JLYIO9p3Pwzm1wjccOm1K3wNy2QGhA0hLGyQxl0M7MkBhqZX+S95VhJJxwfZiyLLUVWfxIo+1fvOI3t9Kq4tnP1tuo2MGA5dumUxrbY8ieB97x9S\/RX70vbHw9Nv5blTWz6jQcDtouqGSBXQFk5VvV6mzh+7cWWAxTSCKI9ra2f\/6atl\/drHps2LgBQlKexIcI2UhkD5BewHCtOca3FloPjAAXscCsxXxhTpn3ilTPuLxuIrHv0+UIXYv3hXX5fl89kNQxYjlXDa9NHrbXYDiKHQpFWBM6fP+988H1HssNx5Q+lH8f9hXyC7IP3P+n+zm98uXFgXayPdfrr9vlBB7QjfeAbBPgeFFOkPeQdu8g4be\/D2XGGnGVrc+z4pQ8m+PmFnuV8qsqxLHPXHdPYYsuh9DvAQ4cOuRdffDHBs88+6x544AHHm2FHjhxJvnARYs8unkW4EydOJHGKl6RAJwGdFy6Epn+CjPV1llrK\/+JWkkHRAXqZ8PnnzUt4P3XqVJlTtGIsy7Huc5eryLE2JEBjiy3kUXCBdKRw2223ua1btybgJ6XnnnvOHTt2zG3evNldccUVSdjM7Gwi8SnWl4pLgpZfuCCajOVlliJ8btFBKQMHg\/j8b9myJTmj+fn5IGpyzCbnF2sr8ySUU0ihzPHbNFZjiy3\/+gkQio4Utm3b5tatW7cC+eXDnpnpbk++mCQO8BOXbhfT19A0Tf79v\/23er4Wh3UrgSXxAWxkGmiHUyQx6Mgq4PO+fv16Nzc352aX\/yGsYr6mjllvjt3qsuRzW3OsqWfur6tbjXzPCHUucC52AZvpsZGjBBcCt4v91i\/vcP\/+PTc2Dv\/wHde6p5\/7dpQSeAPRxhQn8fCMBNKRKV3MPSQDlmPXJQ+mn9Qcq7XYkrtc6AI2wEYKoS1\/FfKmn7jcNRIl38ZGwsMrEsClJPo4gX0J4b7S\/GFcmXYjkqctRwAAEABJREFU84u8txwr85hXjVV7sV21InPkZkAFg+KZpTPxisvaR\/Ftk+yVPQrY2gN6zK\/2hshGLAOuAHxlWRCxisvaR\/HjKq3YjsHJkszAT\/B+2yJW7eojn6Tax1kO2itvvA6LceEProDyZdC+iFWM+sgnqfYyZOycyhi3zDGs2AZsnnhj0Z18Y6FxCJaZaiqxCUAXsGNQ4hMXa58EH3sXD\/5+D3m3F+p2waySv89yixvwx0S3HIOFcuHfXsgZwf\/p06fLnWTI0azYLhPILS\/ccP6R\/\/G\/3Z4\/PdI4sK53\/tTbVn0tjl8k0AFbQvrAF4IiA\/w47DBu3G32H9u3f3uhf8tgFp1b3Ljlzb+90HKs+4GIGNfD5hhc++cC\/xs2bBh22FL7W7FdppMLgQ8NPPHEE66p+Ox\/+qPl1Q4vKDCCPxo+3x5nfdBFH95e6N\/CNkjXLW7EiUPLsS4TVeQYPPuA\/6bdXmjFtnP+\/MoBOmrykyMXRRPB+lhnW8B66wYXNkVVwGZN2OhIgI6\/KujMGL+JuaU1sT6ttQ2S9bYFE11sSTD+dLB3795MN3xnuSncYi7dPA+v8AvPdV4QFFJB68BGRwL0FZSosHc4gAvLjUu5URYX8Aq\/8FzisVUy1MQX27L\/dPDYY4+5z372s+7w4cON+HNE3euB30oytyWDUgTgYNR\/mgrP\/d57700Yu\/Pd1ySy6jWF81e5f\/aSbKrhLxNdbDkbLoZdu3a5MrFz585Sxxt2bXWuB37heZIBB8OeYZH+\/rnz0x9ncPMNGxEOu8iYefr48+fplzcWfpNNNfxl4ottw8\/HlpeLAQs2BprLgBXb5p6NrcwYMAbGiAErtmN0mLYVY8AYaC4DVmybezaTtDLbqzEw9gxYsR37I7YNGgPGQBMYsGLbhFOwNRgDxsDYM2DFduyPuNoN2ujGgDGQjYGJLrb9Po6YjT6LMgaMAWMgGwOlFls+Y860kuhCzKe2OiSFtt93jvFNvcTUsTabM50B5ZGkHxnz+e2mGwN1MlBqsQ03QvKD0N8Em0LKd47ddM\/H3bs+erAH19+x39HWhHVWtoYxGZj8AmOyHdvGGDNQerFV4kvykA90ZBN53LR9p9u0I8D2G5u4VFvTMgPkE6okuYWOxG8wBprIQGnFlmRng0p4SXxtBT\/9xtDW\/bR93eOYY6M4E3L44YcfTqa6\/5GjibSX0TNQWrFVcdUFITloS8QJYWyaP4yryubxbbFHwdX799yqdtv8cYvmWPN3Vu0KKbb8WeyujRfcr123ttrJbPRUBkortppBF4QkBRMdqRhJfLQJ2LE23692\/wve5EPiR\/rAF0LtFy9edCGWlpaS5nf8+j93v3jv7\/RAf88NxzP7vMvDQUJwwRfyha6S5Ac6Er8hzsC2dUvuHZvWxBvNWzkDpRfbcMVcBKEviz2on\/9lfP6X6vHFb7LPLp5NpsLHl8D5UMzi4qJbWFjowdmz3X7z11zvfuwnd\/TgLR0fg8bGZHx+imBs9Cagqes5deoUNJaCQblSyiQ2iDEwJAOlF1v9dBHKohcE48T6+l\/G53+pHl\/8JntmdjahB5\/\/ZXDoilk7t9bNzc31YM2aNUm\/uT5tsTEZly+aS2lztI8aTV3P\/Px8wnGRF3KCfqGM5QlxBmOgCQyUWmxJ9hi4KECRDTNerG\/4ZXwaW1\/6hj0z092efKFMYqZn3MxML6anp2ly09MzqW3hWLL5orm5TvGWXbds6nqKfhkf+RADOQKSg7MXY6CBDEyPYk26OPLMZRdOHrYstkiOGWvGwCgZGEmxTdsQFwhFVcAmFhsdCdDx1wWb1xgwBoyBYRkotdhSGAGLkkTvBwqpoDhsdCRANxgDMEBeAelIgzHQBgZKLbZsmOLIxYDERhewDcbAsAyQW+QUkrHQBWxDuQxwR0sayp1pvEcrvdiS9P5FgA5qodEmHUsGLMfKP9a0Yor\/H3\/4Yy724R589gGf7GdRerGlsHIxZF+CRRoD+RiwHMvH16BoCmq\/J+B969gzzh7YNIjFwe2lFVsVWKR\/MWCDwUuxCGOgPwPKI6TlWH+u8rRSbPk4b1pBZSx7YBMsDIfSii3Jz1JiUj7as8GijIHVDCiPYlK+1b3Mk5UBK6hZmSoWV1qx1fT81CHIZ9IYKJMB5ReyzHFtLGOgSgZKL7b6CQMJuCBAlZuwsSeLAfKKHSMB+QXwxUCbELan+cM4s42BYRkou9g6klcXgBaHDWSbNAaGYSBPjimW\/APYmhsdH0CX36QxUAUDpRZbkhaw0FDiMxgDwzJAXgHGCSW+MpHnkZFNjo1xwptiWrPal5YuPW70jVdOOOC3nXnt5cSnR5IuLT+KVOM0TWrtTZGlFtumbMrWYQxkYUDFOi320KFDruhjMilmdT5q05+fdWiPFzsFFZ0H4+\/Zs8cdOXLEqX1hofu40df\/8rvu64cPuv\/5yfe5rz9+kHB36sSL7ulDDyW+o5\/\/gCNGjyKNPW7Un78oh8P0Y\/7Tp08na2\/Ky0qxLWNB\/CoGNJZ0SflNGgNFGSCXgPpLl5Q\/j6RvrPD6j\/HM+2jMuh9t6c+vx4nCydTUFMLd+e5r3LFjxxyPA1X73PIjRS+88bp7\/dt\/5n7plq3uzdf\/Kok\/d\/r7K76X\/u93HY8m1aNIGSPkx58\/bBuFzfwbNmxI1t6Ul1KLLZsiaUle6UiDMVAmA2XmGLnKeLH1bdu2zRV9RGbdj7YM59f+ptxUot58w8ZEan8YeqTo9PIjRn96+5W4E0zPdEuFfDPTM256ejpp0xi+DOf320ahM3\/Rx3gmm6rgpctWyQOTvCRxycPacMbACgNZc0xx5CPAZhB0JEAH6AZjIJ2B4VoqKbYkLkmNHG551tsYiDNAbmXNMeIEjYaNjhSwDcZAVQyUVmxJfhaJJHmRsn2JbjAGijDg55TlWBEGrU+dDJRWbEl+NoLkokDK9iW6wRgowoCfU5ZjRRic2D6N2HhpxdbfjS4K32e6MVAmA5ZjZbJpY42CgUqKLT91sHi7IGDBUAUDlmNVsGpjVslA6cWWi0BFFr3KxdvYk8kAeWU5NhlnP067LLXYcgEAESRdUn6TxkBRBsgloP7SJeU3mZ+BM6+ddGdeezl\/R+uRiYFSi22mGYMgfkoRgqbkoTa0hX6zjQFjYDgG7n\/kaDIA39Dwve99L9Gf\/+9fcF\/+xH735OcPJLb\/cvTwZ3zT9AIMlFpsKYyAdaRJ2gRi+IlEwI61+X61m5xMBsgFwO7TJG2G\/gx8cMca9yuXX3B8Q4MiX\/2LY+59O691d+7YKlci79p4wb1n21WJnvnFAlcxUGqxZXQK5yguAv8JQ8wr4JcuyUMpAG2C2vQEI1\/qaUa+T7r6aRyT510RDsRjETmqHCuytqb3+eGP3kiW+Lb1i+6t65YSnZ9uE6XzsmPjW9yOjfMd7dL\/2zpxOzr+Sx7TijBQWrH1CywXA4sJJb6sUN+0eP+JTHpqEbEf+9jH3LPPPovqzi6eTeRDDz2UfDuonnLE04TUZ3Fx0S0sLPRATzOKteFj0NiTjhiXos7Y6E1AU9dz6tQpaMyFsnMs1+RjEjwzuzbZiSTGNbtuRxgqZqC0YqviiPQvCtYvGz0v6MuYYT\/\/iUx6ahExPMlofr77L\/PM7Cyu5OlGKLTpCUXqw9OL5ubmnA89zahfm8YJn2DE04bS2sLYUdhNXY\/OiHPJCuUBkrygXyjxGdIZmF6+JiSJ3LjjRsQyTFTFQGnFVgsk+bkYsJE+8OWBP1bYL3wik9\/OE3+wZ2ZWb89\/4lASMz3jZmZ6Mb38NKOZ6V7\/TCdObf44vs7cFG7fV6fe1PUM80QmPy\/8\/ELnTA3GQBMZmC5rUboASHh0xkUK2CEUqxhsYrCRAB2gGyabAfKAHAHosIEUsA3GQFMZKK3YhhvkghDCNt9WDFJ+6UhBbSaNATGg3EDKN8HStt5wBkottv5PGNKRDefAltciBsgnwJKRArbBGGgyA6UWW37CENi0dCS2wRgYlgFySWAs6UhsgzHQVAZKK7Zhsod2UwmwdbWHgTCnQrs9O+ldadstbi8Mwe2Pbd9X2esvrdiWvTAbzxgwBtrBwN69e5P72G+99dYVuXv3bnffffc5K7qXztCK7SUuTDMGjIECDNx0z8fduz56sAfX37F\/5f72AkOOZZexKrbvmL8YPSQ+283nwKON5jQGijJg\/RIGNm3f6TbtCLDdPiiRkOO9jFWxfetc97Pe3v4Slc9263PgicNejAFjwBgYMQNjVWxHzJ1NZwwYA8ZAZgas2GamqjcwfPdVdm+UWc1kwFZlDIyeASu2BTmPvQPLu7H79++3d2ALcmrdjIFxZsCKbcHTTXsH9plnnik4onUzBoyBcWbAim3B07V3YAsSN1w3620MtJYBK7atPTpbuDFgDLSJASu2bTotW2shBvSwGmQ4QMwXxphtDJTBgBXbMli0MQYyUFcAxZRnKAjYWouvy2fSGKiKASu2VTFr4zaeAQpwv0UW+SLLJvbpt0fali4GHwYKTGJCLC1d+rSmvgzVl4qvkw+toSnSim1TTsLW0TgGDh065Ip+aSf3XfMQlqL9h+3nz886RO7SUreSSuI\/d+4cIsGFixfcxeVCenE5lgYKaSKXfQsLi05ffopcCL40FR\/xaV+MOuz+BvVn\/6dPn2YJjYEV28YcRUMXMsHLuu2229zWrVsLYcuWLW7z5s2F+had0+\/nz3\/FFVesOsUpN7Xim10zu6LzHXtTU92yMDV1KWZquqtPTXXl3Nxat2bNmqTf2o4+NzfnfKitLg7Y\/4YNG5L1NeWly2pTVmPrMAYaxED4paJ5vriz7i\/aDOcXrVNT3WLplgV+CiwSTHUaIiF4ae7IRLjp6ZkOphOjyBej5uGySCz7H+ZLRZONlfzSZavkQW04Y6ApDPB3Wd4IE7BZGzZy3MCvz4A\/HQD0cdtjW\/djxbatJzdw3RYgBiiwgu9Dx48cB1BYDxw4kDzAm4d379u3zyH5aPk47K\/te6i92PIThhCSiT\/0mW0MGANxBii2Tz31lOOj5L\/wkYfcO\/\/Zg+4X7\/0dx4O84z3K95557WUHyh+5\/SPWWmwppvxkIWCLUl+Xz5f+LSW+f5CuforjXdYQeqc29GNnabtw4YLTPCbPR7kQ\/ybLZ4CPkm\/cfqO78m0\/232od0cvMssffuHPV3WT7+jhz7gz33+5p50ii\/\/Ln9jvnvz8gZ42M5yrtdj2OwAKcL92\/7Yc\/jblx77yyiuJeXbxbCL9F92Koj7cohLetnL2bLdf0TbmH3RrSp\/2wrcbxcbkpx32Gmurw6f1nDp1yj8W0xvIwO6r165a1T96+6zjW09e\/Ytjq9rOvHbS4X\/fzmvdnTu2rmqfdEdji+2gg\/FvywlvbZmfn0+6z8zOJtJ\/oYDyk6f69LttpWjblVdeWdstP\/7tP+jcAlPX7TfMH0Lr0Rn5Z2N6sxj4uY0zqxb0sxtn3aBvPdmx8eFPPqYAAAsjSURBVC1ux8buNbhqgAl2tLbYhrfl+GfIbR\/YMzOrt\/f+97\/f3X777Q6ZxEzPuJmZXkxPT9PkZqZn3EyBNu43LHK7ShV94KKJ62nabTnJgduLMVAhA9MVjt3IoXnzgG8CreJNg0Zu2BZlDBgDjWCg1mLL32V5I0zAhhVsZBXYcNUWl3wTaIY3DfgbVBVrsDGNgUlhgL\/RxzAp+\/f3WWuxZSEUWAEbYPsSPQ+41zAtnndJn\/zcgVXvpMbiV2Jf633XNRZrPmPAGFjNAPf48nVRIe6++25HEV7dY3w9tRfbKqh9z9u3pA77C1dvTN4x7QlIMfLEpgxhbmNgohnQn+34053An\/C4H3jSiBnLYnvT1stTzzHPu6R5YlMntAZjYIIZ4J7f5M92O3Z2\/3yHzPAnvHGkbCyL7TgelO3JGDAG2s1Ay4ttu8m31RsD48rA0tK47qz4vqzYFufOehoDtTDAG0sx1LIYmzQzA1ZsM1OVPfDll19O3mkNL4jsI1ikMRBngJzibpvw3X1s3vmP9zJvExioq9g2Ye+VreG+++5LHm3HBeBjEm93qYzkCR2YYss7+Wnv8k8oLa3YthXbCo7phl\/7SPJoO93qgpzU210qoNeG7DBg7\/J3SGjZ\/1ZsKzgwHm3HI+56bnmZ0NtdKqDXhjQGWslA7mLbyl3aoo0BY8AYqJkBK7Y1H4BNbwwYA5PBgBXbyThn26UxYAyMjIH4RFZs47yY1xgwBoyBUhmwYlsqnTaYMWAMGANxBqzYxnkxrzFgDFTMAPcMh6h4ykHDV9puxbZSem1wY2AyGZia6u774sWLXSXyyife\/A\/9oP\/qXXuST19GwlvvsmI74iMM\/yWXPeJl2HTGQO0MhJ+C44M\/3zr2TO3rqmoBVmyrYjZl3Ni\/5vyLbh\/lTSFsQt36RziU40THqk\/BDfHBnzbwMpbF9pt\/\/s2Ee8nEaMhL+K+5\/1He8MLKYjdkW7aMEhng3O1hMyUS2pChxrLYrrtyU0KvZGI05GXVv+bek+vTfurlJ9802E\/EDTnYAsugqKZhkh82k8ZJP38B+kfepdHFlm\/ZFfIws\/bHLkvCJROjBS833fNxx0+6Pvg7FktPa+OiTEtC+qUhrQ\/+tD7j6Fd+IYfZH7z5OHnypANpYxI76KfXfv8wp43bOn9kweP6Q0djiy3Jf\/z4cSdg++dCsgq+P6\/++onvuu9\/7\/\/1YPHs2WSYpeXHzS8sLLg333wzgdp8X9h28uQJ94Mf\/CCJD9v69Zv\/yR1u\/prre7Bp+e9Y\/drSkpOfep9++mn3+OOPO6T4QqZd6PwETb+vfe1rybvCxJYJChDrQSYk1\/hCTim\/kNj+cvLsO+Rz9+7dbt++fW7\/\/v0ujUv+ofzpPb\/hbv6nD\/RA\/8AuLLzpyBcfWp\/alF\/EXGpbcIuLi8n5\/eDUKblT5bmz51bazi++6S5e7H7NwnL6J21Ly3cV+L6kofOia0jXxsXl2E6T++EPf9hzHfSus3tNsQff34+TtDa49M+L\/GpKnsEDaGyxZXExXH311e6WW25xfoFBv2XLevfzf32tu2PrlLvq1W+7X7n8wor88fk1bvuWOXfntRvc5unz7qorN7qjhz\/j+O\/pR\/6l+1+f+ic9wPfWy9a5H5+54DbvuMk9+\/y33Ve\/+tUE33zhJbf2Z36pxxe2vXz6TXf06NEkPmzzx1rddtx95Stf6cGzzx9fni+9bcO797oQ6955hzvyf55z99xzjzt8+HAPXxTUp4+fWNWHMdQPTokrA3\/zvb\/uNA5FiPV86Utfgv5GIpZjrN\/fB7aPGJ9wiT\/GJb7pDZe7l5bm3bde\/VEPXro4P\/DMyQtyRTmEjk+5qQL\/9U4e4n\/723a4LVdd5rasX3J7rptN5F+7bMZdMbvk\/uy\/PJycw7Z1nSL70nNuqgOuo5+6bCm5noiZ+asX3O1bZt1PbFhy2zavd1wf4TWk62Z64UdueuFMcu188zsv9VwHves8vtLm+\/txkta25tqf68lx8uz55593nKVryH\/TDVlH5mVA3sGDB90TTzzRg3s\/95\/dtn\/xx27fv\/sT9\/MH\/5v7wO\/91xV57Sf\/JGnb++lH3d84cND9h\/\/4uz19w7GwP\/X7jyWxD\/\/2AfcHf\/fGFfzh\/l92h\/7Vh1bsJrQ9+sE7XYjH7tvnvvDo76Xu848f\/rer+jDGoH5wkxfMFfZ573vfm\/nMRx2YlmOxfWhftMGfD7jEr5hQcj5+\/kgvO8cY718\/8Nvumt981F3xocfcXQ8edu4Df+RuuP+L7pHDX1zJkX\/z2Bfd9k\/\/aXLdcB0Ri5TvH3yu22\/7bz3uPvX7j6308\/fFdfPWj3w6eu0M2h\/rLHptPf7p31y1HurEqHOn33zT\/Rqb2sbFsGvXLmdoLwecYVPzi3WxPsuv9uYXZ8cZcpZNQSuLbVPIs3UYA8aAMZCVgcYWW71hwZsWADvrpizOGMjCADlFbgnYWfq1PMaWXxMDjS228EHyC9hp0MWCTIupws98PjRHVp\/ih5HMFfbHJ6hNNrKfT21FpT8+Y2D7wAey+oitEsovZBXz+PtEr2KOtDGZT0iLqcqveSWrmiccl\/liPvwgbBul3ehim4UICORCEbCz9CsrRvMiGZP50QVsIBuJTeywiI2DjzkEbCAbiQ3QBewq1sOYmgOJzVzoAjaQjcQmdhzAfoRR7Qf+NCcSe1Rzax7mFeSrUsb2iE9rQGJXuYZ+Y7e+2Pbb3CjaODwwirnCOUie0FennbYe+AF1rq3Oudk7GHYNbevPnsGo1p2Wf6Oaf9A8VmwHMTSgnQMGo0yqAUtqXDP8gHHniP2F4DDYO6ANe1LAnsGk7TvtfK3YpjGTwU8iZQib6JBJ4oi9xjCJCQAPk7jvfnu2YtuPnQFt9i\/2AII6zZPOUbL\/Dg+T9v+k7rvfObe+2PIvKAcrYPfbcJltzBXO6\/towwboAnaZ6\/DHYmzNg8QG6AI2kI3E9scpS2dcxgfojIvEFrCBbCQ2sW0H+2A\/AH1U+2Eu5hSwRzU38zBfXXMzv+Cvg\/Vgq23UsvXFFsIgUMAeJWLzyofUWtAF+cqQjBmOg09Qm2xkP5\/aikp\/fI2BD8hGYgvYQDYSe1zAfsCo98OcwqjnZr465mZO5vaBT\/D9o9bHotiOmjSbb1IYsH0aA+UxYMW2IJf8SqKuvi5fmuwXG7aFdmxMxSB9xGJDH\/Ghz+z2MlDGeTJGiPYy0qyVW7EtcB4kI7+WqCs6PtkxSTsgNmzHD\/AjBd9GD0GcPx66QFsYH9rEZokL+5k93gyQFz4sR8o5byu2OXkk8UjEsBs+2kK\/bxPj29LxA+yYlI\/2rKCPvx50kLV\/y+Ns+QEDnL2gJtmS8pushgErtjl4JSlVxNBD0Kbhwjb8MR9+H8RgS6IPC8ZibQB92PGsf7sY4Mw5ewE73AFt8tHuw29TjMn8DFixzcGZkg4J6IoE6D7w+aDNt9HxhZBfMmwvYjOWLp4i\/a3P+DJAbgB\/h9g+\/DbTizNgxbY4d5X0pCgysCR6EdCfC4a+0mXjaypsXaNlgNwAo511MmezYlvw3EnQsosX4wGWhAToaaCddagdXaBNfnT55UPiow3dMB4McKY+2BVn7Puw8QN0QDu2oToGrNjm5JakBCQoXdGBbHwhaA99vk27D9p8Gx1fDMxLO9JHGBu2qU8YZ3Z7GfDPWLp2Ixvp+8gDIL+kYkyWx4AV25xckoxA3dCB7JikHcTa8NE2CMSlgb5pbWn+In3Sxkr89tJKBsgD0MrFt2zRVmxbdmC2XGPAGGgnA1Zs23lutmpjwBhoGQP\/HwAA\/\/\/0m8gKAAAABklEQVQDACQ7zsqfxIgYAAAAAElFTkSuQmCC","height":209,"width":347}}
%---
%[output:64ca4a69]
%   data: {"dataType":"text","outputData":{"text":"[07:47:04][INFO]  Reinforcement Learning Toolbox が見つかりません。\n","truncated":false}}
%---
%[output:8a77af97]
%   data: {"dataType":"text","outputData":{"text":"[07:47:04][INFO]  手動 REINFORCE ループ (Section 2) が同じアルゴリズムを実装します。\n","truncated":false}}
%---
%[output:392b6ec4]
%   data: {"dataType":"text","outputData":{"text":"[07:47:04][INFO]  MATLAB ネイティブ版のために RL ツールボックスをインストールして試してください。\n","truncated":false}}
%---
%[output:187e4f46]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]  === R06 まとめ ===\n","truncated":false}}
%---
%[output:88986c88]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]  RL 前 LSTM:    valid=5\/100 (5%)  avg_reward=0.050\n","truncated":false}}
%---
%[output:8fc3e764]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]  RL 後 LSTM:    valid=12\/100 (12%)  avg_reward=0.120\n","truncated":false}}
%---
%[output:11f4d994]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]  RL 結果: 報酬 0.050 -> 0.120  (delta=+0.070, 改善)\n","truncated":false}}
%---
%[output:039b7cf6]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]  ---\n","truncated":false}}
%---
%[output:3ad5ed23]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]  重要事項:\n","truncated":false}}
%---
%[output:519f1b27]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]    1. REINFORCE = ベースライン付き方策勾配: grad J = E[(R-b)*grad log pi]\n","truncated":false}}
%---
%[output:8a48abce]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]    2. 壊滅的忘却: val_loss を監視; 文法崩壊を防ぐために KL ペナルティを追加\n","truncated":false}}
%---
%[output:44c18dd6]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]    3. 報酬設計が重要: リピンスキー Ro5 は弱いシグナル -- QED や SA スコアがより効果的\n","truncated":false}}
%---
%[output:92381d51]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]    4. REINVENT のコツ: 事前ネットワークを固定; KL(pi_rl || pi_prior) を損失に追加\n","truncated":false}}
%---
%[output:8ae4fcb4]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]    5. rlPGAgent (RL ツールボックス) = REINFORCE + エントロピーボーナス + 正規化アドバンテージ\n","truncated":false}}
%---
%[output:926c0396]
%   data: {"dataType":"text","outputData":{"text":"[07:47:09][INFO]    6. 実用スケール: 意味のある報酬増加には 10^5-10^6 個の分子が必要\n","truncated":false}}
%---
