%[text] # R05: 分子言語モデル -- SMILES生成
%[text] EasyMolKit Research -- Layer 4
%[text] ストーリー: 生成的分子設計は初期創薬研究を変革した。固定ライブラリから数百万化合物をスクリーニングするのではなく、生成モデルは目的物性を満たす全く新しい分子を提案できる──探索可能な化学空間を劇的に拡張する。
%[text] **重要な洞察:** SMILES文字列はまさに「言語」である。C, N, (, =, \# などの文字は自然言語の構文規則に対応する文法規則（SMILES文法）に従う。これにより、テキスト向けに開発されたシーケンスモデル（LSTM, Transformer, GPT）を分子生成に直接適用できる。
%[text] **この教材では以下を行う:**
%[text] 1. FDA承認薬 500 分子（fda\_drugs.csv の 200 種と ChEMBL の Phase-4 承認薬）のSMILESから文字語彙を構築する。
%[text] 2. バイグラムマルコフ連鎖を構築する: 訓練データの文字間遷移をカウントして遷移確率テーブルを作成する。
%[text] 3. テーブル参照でSMILESを生成する（訓練不要）。文献で期待される有効率: ~20-35% -- 局所的な精度は高い。ただしこの教材の設定（訓練 500 分子、N=300 サンプル）での実測は ~9% で、期待より低い。実測値はセクション 8 の注記も参照。
%[text] 4. マルコフモデルの失敗を診断する: 括弧の不一致、未閉鎖環（1文字を超えるメモリが必要 -- LSTMの動機付け）。
%[text] 5. シーケンスをエンコードし、時間方向逆伝播で長距離依存関係を学習する文字レベルLSTMを訓練する。
%[text] 6. LSTMでSMILESを生成し、マルコフベースラインと比較する。 \
%[text] REINFORCE（創薬適性への方策勾配RLファインチューニング）については、R06: r06\_reinforce.m を参照（Reinforcement Learning Toolbox が必要）。
%[text] 学習目標
%[text] - SMILESを形式言語として理解し、LM訓練を化学構造の確率的モデル学習として捉える
%[text] - 訓練データからバイグラムマルコフ連鎖を構築し（勾配降下法不要）、小規模データセットで帰納バイアスが重要な理由を理解する
%[text] - SMILES生成の失敗を構造エラー種別（括弧・環閉鎖・原子価）で診断し、メモリ要件と関連付ける
%[text] - カスタム訓練ループで文字レベルLSTMを構築・訓練する（時間方向逆伝播, BPTT）
%[text] - 温度サンプリングによる自己回帰デコーディングを実装する
%[text] - 生成モデルの4つの標準指標を習得する: 有効性・多様性・新規性・物性分布重複
%[text] - REINFORCE（Williams 1992）を方策勾配アルゴリズムとして理解し、RLと分子生成（REINVENT）の接続を把握する\[R06 r06\_reinforce.m で詳解\]
%[text] - スケーリング課題を認識する: 小規模コーパスでは汎化でなく記憶が生じる-- 本番モデルは10^6〜10^7分子を使用 \
%[text] 前提条件
%[text] - A05（ニューラルネットワーク物性予測）修了 -- カスタムDLループ
%[text] - Deep Learning Toolbox（dlnetwork, lstmLayer, adamupdate, dlfeval） \
%[text] 動作環境Deep Learning ToolboxはSection 7〜9に必要です。MATLAB OnlineとDesktopの両方に対応しています。GPU不要。最新CPUで全訓練が完結します。
%[text] **所要時間:** 45-90分（R06 r06\_reinforce.m のREINFORCE RLセクションは追加で30〜60分）
%[text] データ`data/list/fda_drugs.csv` -- FDA承認薬200種（ChEMBL, CC-BY-SA 3.0）
%[text] 参考文献Gomez-Bombarelli R et al. (2018) Automatic chemical design using a data-driven continuous representation of molecules. ACS Cent Sci 4:268-276. doi:10.1021/acscentsci.7b00572 \[VAEベースSMILES生成モデルの先駆的論文\]
%[text] Segler MHS et al. (2018) Generating focused molecule libraries for drug discovery with recurrent neural networks. ACS Cent Sci 4:120-131. doi:10.1021/acscentsci.7b00512 \[LSTMベースSMILES生成と転移学習\]
%[text] Olivecrona M et al. (2017) Molecular de novo design through deep reinforcement learning. J Cheminform 9:48. doi:10.1186/s13321-017-0235-x \[REINVENT: 分子生成へのREINFORCE -- Section 7の基盤\]
%[text] Williams RJ (1992) Simple statistical gradient-following algorithms for connectionist reinforcement learning. Mach Learn 8:229-256. doi:10.1007/BF00992696 \[REINFORCEアルゴリズムの原著論文\]
%[text] Brown N et al. (2019) GuacaMol: benchmarking models for de novo molecular design. J Chem Inf Model 59:1096-1108. doi:10.1021/acs.jcim.8b00839 \[生成モデルの有効性/多様性/新規性/KLダイバージェンス指標\]
%[text] Polykovskiy D et al. (2020) Molecular sets (MOSES): a benchmarking platform for molecular generation models. Front Pharmacol 11:565644. doi:10.3389/fphar.2020.565644 \[MOSESベンチマーク: 生成モデルの標準評価プロトコル\]
%[text] Hochreiter S & Schmidhuber J (1997) Long short-term memory. Neural Comput 9:1735-1780. doi:10.1162/neco.1997.9.8.1735 \[LSTM原著論文\]
%[text] **実行方法:** Ctrl+Enter でセクションを１つずつ実行
%%
%[text] ## Section 0: セットアップと設定
%[text] どのフォルダーから実行しても動くように、EasyMolKit のルートフォルダーを探して移動する。
emkStarts = string({pwd, fileparts(which("logInfo"))});
if matlab.desktop.editor.isEditorAvailable, emkStarts(end+1) = fileparts(matlab.desktop.editor.getActiveFilename); end
for d = emkStarts
    while ~isfolder(fullfile(d, "src", "+emk")) && d ~= fileparts(d), d = fileparts(d); end
    if isfolder(fullfile(d, "src", "+emk")), cd(d); break; end
end
addpath(genpath("src"));
logSection("R05", "Section 0: Setup and Configuration", "Research L4"); %[output:29247eca]
rehash toolboxcache;   % flush package cache -- ensures newly added src/ files are visible
emk.setup.initPython(); %[output:0e868305]
%[text] --- ツールボックス利用可能確認 ---
hasDL = license("test", "Neural_Network_Toolbox");
if ~hasDL
    error("emk:r05:missingToolbox", ...
        "Deep Learning ToolboxはSection 7ー9に必要です。");
end
logInfo("ツールボックス: Deep Learning=%d", hasDL); %[output:389c68d9]
%\[text] -----------------------------------------------------------------------
%[text] **Section 0a:** 調整可能なパラメータ（実行前にここで変更）
%\[text] -----------------------------------------------------------------------
HIDDEN_SIZE   = 64;     % LSTM隠れユニット数 -- 下記CORPUS_TARGETに基づき自動スケール
DROPOUT_RATE  = 0.30;   % ドロップアウト確率
LEARN_RATE    = 8e-4;   % Adam初期学習率 -- 下記CORPUS_TARGETに基づき自動スケール
N_EPOCHS      = 150;    % SL訓練エポック数
                        %   150でval損失のプラトーが顕著になる（主要教育ポイント）；
                        %   スモークテストは20に短縮可能
BATCH_SIZE    = 32;     % ミニバッチサイズ（n_train以下が必須）
MAX_SEQ_LEN   = 100;    % 最大パディング後系列長（START + ENDトークン含む；90でコーパスの4.5%が打ち切り）
TEMPERATURE   = 0.85;   % サンプリング温度 -- 下記CORPUS_TARGETに基づき自動スケール
                        %   有効率が持続的に20%を超えた後のみ0.6-0.75に下げる
N_GENERATED   = 300;    % 評価用生成SMILES数
                        %   300で二項分布SE ~2.6%（100の~3.5%比）になり、
                        %   マルコフ vs LSTMの信頼性の高い比較が可能；最大系列長100で生成は約4.5分
CORPUS_TARGET = 500;    % 訓練対象分子数
                        %   200: ローカルCSVのみ（ネットワーク不要；~1分）
                        %   500: ローカルCSV + ChEMBL Phase-4取得（初回約50秒；合計約5分）
                        %        --> Markov ~9%, LSTM ~5%（実測の一例）: 対比が教育ポイント
                        %   ネットワーク不安定時は200に変更
AUGMENT_FACTOR = 1;     % 1に設定: このデータスケールではオーグメンテーションはノイズを加えるだけ
%[text] コーパスサイズに応じたアーキテクチャの自動スケール。
%[text] **コーパスの大きさに応じて HIDDEN\_SIZE を変える:** 200 分子は 64、500 分子以上は 128（下のコードのとおり）。
%[text] **この教材の実測（500 分子、HIDDEN=128）:** パラメータ 79,621、param/token 比 4.39。比が 1 を超える過パラメータ化だが、val 損失が早期にプラトーになり、記憶ではなくアンダーフィットを示した（セクション 7 の注記）。
%[text] **目安について:** 「param/token 比を 3〜6 倍に保つ」という経験則は出典を確認していない。比を表示して、損失曲線で判断する。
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
%[text] 勾配クリッピング閾値（テンソルごとのL2ノルム；1.0でLSTMを安定化）
GRAD_CLIP_NORM = 1.0;
%[text] 特殊トークン文字（SMILES文字列内に絶対現れてはならない）
START_TOKEN = "^";
END_TOKEN   = "$";
PAD_TOKEN   = "_";
logInfo("R05: セットアップ完了 (HIDDEN=%d  EPOCHS=%d  TEMP=%.2f  AUG=%dx)", ... %[output:group:2a428939] %[output:3a55f118]
    HIDDEN_SIZE, N_EPOCHS, TEMPERATURE, AUGMENT_FACTOR); %[output:group:2a428939] %[output:3a55f118]
%[text] Python/RDKitのウォームアップ
mol_warmup = emk.mol.fromSmiles("C");
clear mol_warmup;
%%
%[text] ## Section 1: SMILESコーパスの読み込み
logSection("R05", "Section 1: Load SMILES Corpus", "Research L4"); %[output:86fa8076]
%[text] **概念:** 言語としての SMILES。SMILES（Simplified Molecular Input Line Entry System）は分子構造をコンパクトなASCII文字列として表現する。原子・結合・環・立体中心は正式な文法に従いそれぞれ1、2文字に対応する。正規 SMILESは唯一の表現を持ち、非正規 SMILESは同じ分子を複数の方法で記述できる。
%[text] SMILESが正式文法に従うため、SMILES訓練された言語モデルは: (a) 構文的に有効な文字列を生成できる。(b) 化学規則（環閉鎖均衡・原子価）を暗黙的にエンコードできる。(c) 「化学空間」の分子構造間を補間できる。
%[text] **コーパス:** fda\_drugs.csv の 200 種に ChEMBL の Phase-4 承認薬を加えた 500 分子（CORPUS\_TARGET = 500）。意図的に小規模なデータセットであり、CPU上で数分間に訓練を完了でき、損失のプラトーを目視できる（主要教育ポイント）。本番モデル（REINVENT, MolGPT）はZINC/ChEMBLからと10^6--10^7分子で訓練する。
%[text] ---- マルチソースコーパス読み込み ----
%[text] **ソース優先度**（重複除去後、`CORPUS_TARGET` に切り詰め）:
%[text] - `CORPUS_TARGET <= 200`: fda\_drugs.csv のみ（200 種のキュレート FDA 薬）
%[text] - `CORPUS_TARGET 201-500`: fda\_drugs.csv + ChEMBL Phase-4 承認薬のみ（everyday\_chemicals / forensic\_challenge は意図的に除外: 小規模 N で混合ドメインはモデル品質を低下させる—異質なソースからは一貫した SMILES 文法を学習できない）
%[text] - `CORPUS_TARGET > 500`: 全ローカル CSV + ChEMBL \
smilesCombined = strings(0, 1);
t1 = readtable("data/list/fda_drugs.csv", TextType="string");
smilesCombined = [smilesCombined; t1.SMILES];
logInfo("Local fda_drugs.csv:          %d 行", height(t1)); %[output:7cc6d99e]
if CORPUS_TARGET > 500 %[output:group:805a8662]
    % 大きNのときのみ異質ソースを混合する
    t2 = readtable("data/list/everyday_chemicals.csv", TextType="string");
    smilesCombined = [smilesCombined; t2.SMILES];
    logInfo("Local everyday_chemicals.csv: %d 行追加", height(t2));
    t3 = readtable("data/list/forensic_challenge.csv", TextType="string");
    smilesCombined = [smilesCombined; t3.SMILES];
    logInfo("Local forensic_challenge.csv: %d 行追加", height(t3));
elseif CORPUS_TARGET > height(t1)
    logInfo("コーパス 201-500: FDA薬 + ChEMBL承認薬のみ使用"); %[output:006dc95d]
    logInfo("  (everyday/forensic除外 -- ドメイン混合は小規模Nのモデルを劣化する)"); %[output:6ecffe93]
end %[output:group:805a8662]
logInfo("ローカルコーパス: %d SMILES (ChEMBL取得前)", numel(smilesCombined)); %[output:2e7d9a50]
CHEMBL_CACHE = "data/list/chembl_extended.csv";
if CORPUS_TARGET > numel(smilesCombined) %[output:group:81878c96]
    nFetch = CORPUS_TARGET - numel(smilesCombined);
    cacheInsufficient = false;
    if isfile(CHEMBL_CACHE)
        cacheT = readtable(CHEMBL_CACHE, TextType="string");
        useN   = min(height(cacheT), nFetch + 150);  % 重複除去ロスのための追加ウィンドウ
        if height(cacheT) < nFetch + 100
            % キャッシュが小さすぎる（例: 前回の実行で必要数未満の取得が行われた）
            logWarn("ChEMBLキャッシュは%d行のみ。~%d行必要。再取得中 ...", ...
                height(cacheT), nFetch + 150);
            cacheInsufficient = true;
        else
            logInfo("ChEMBLキャッシュヒット: %d / %d 行読み込み", useN, height(cacheT)); %[output:4c2af4cc]
            smilesCombined = [smilesCombined; cacheT.SMILES(1:useN)];
        end
    end
    if ~isfile(CHEMBL_CACHE) || cacheInsufficient
        logInfo("ChEMBLから~%d SMILESを取得中（初回は~50秒） ...", nFetch);
        BASE_URL_C  = "https://www.ebi.ac.uk/chembl/api/data/molecule.json";
        FILTER_C    = "max_phase=4&molecule_type=Small+molecule&withdrawn_flag=0";
        PAGE_SIZE_C = 100;
        opts_c      = weboptions("Timeout", 30, "ContentType", "json");
        fetchedSmiles = strings(0, 1);
        offset_c = 200;   % fda_drugs.csvとの重複200分をスキップ
        nWant    = nFetch + 150;  % 重複除去後に十分な数を確保する大きめのバッファ
        while numel(fetchedSmiles) < nWant
            lim_c = min(PAGE_SIZE_C, nWant - numel(fetchedSmiles));
            url_c = sprintf("%s?%s&limit=%d&offset=%d", BASE_URL_C, FILTER_C, lim_c, offset_c);
            try
                data_c = webread(url_c, opts_c);
            catch ME
                logWarn("ChEMBL取得をoffset=%dで停止: %s", offset_c, ME.message);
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
            logInfo("  ChEMBL offset=%d -> %d 取得済み", offset_c, numel(fetchedSmiles));
            offset_c = offset_c + numel(mols_c);
            pause(0.3);
            if numel(mols_c) < lim_c; break; end
        end
        if ~isempty(fetchedSmiles)
            [~, ~] = mkdir(fileparts(CHEMBL_CACHE));
            writetable(array2table(fetchedSmiles(:), 'VariableNames', {'SMILES'}), CHEMBL_CACHE);
            logInfo("%d ChEMBL SMILESをキャッシュ -> %s", numel(fetchedSmiles), CHEMBL_CACHE);
            smilesCombined = [smilesCombined; fetchedSmiles(:)];
        else
            logWarn("ChEMBLの取得結果が0 SMILES -- ネットワークを確認してください。ローカルデータのみ使用します。");
        end
    end
end %[output:group:81878c96]
%[text] 重複除去後、CORPUS\_TARGETに切り詰め
smilesCombined = unique(smilesCombined);
logInfo("重複除去後: %d 尋一SMILES", numel(smilesCombined)); %[output:095e7494]
if numel(smilesCombined) > CORPUS_TARGET
    smilesCombined = smilesCombined(1:CORPUS_TARGET);
end
logInfo("訓練用コーパス: %d (目標=%d)", numel(smilesCombined), CORPUS_TARGET); %[output:0d4c7250]
%[text] RDKitでSMILESを検証
validMask = false(numel(smilesCombined), 1);
for k = 1:numel(smilesCombined) %[output:group:2b647e18]
    try
        validMask(k) = emk.mol.isValid(smilesCombined(k));
    catch
        validMask(k) = false;
    end
    logProgress(k, numel(smilesCombined), "SMILES検証中"); %[output:86aa5191]
end %[output:group:2b647e18]
smilesAll = smilesCombined(validMask);
N_MOLS    = numel(smilesAll);
logInfo("有効SMILES: %d / %d", N_MOLS, numel(smilesCombined)); %[output:6bfb1fba]
%[text] 文字長分布
lengths = cellfun(@strlength, cellstr(smilesAll));
logInfo("SMILES長: min=%d  median=%.0f  max=%d  mean=%.1f", ... %[output:group:3d835cd9] %[output:6191fab8]
    min(lengths), median(lengths), max(lengths), mean(lengths)); %[output:group:3d835cd9] %[output:6191fab8]
pctTruncated = 100 * mean(lengths > MAX_SEQ_LEN - 2);
logInfo("打ち切りされた系列 (> %d 文字): %.1f%%", MAX_SEQ_LEN-2, pctTruncated); %[output:34d07dd1]
figure("Name", "R05 SMILES長分布"); %[output:2bb27021]
histogram(lengths, 20, FaceColor=[0.2 0.5 0.8]); %[output:2bb27021]
xlabel("SMILES長（文字数）"); ylabel("件数"); %[output:2bb27021]
title(sprintf("SMILES長の分布 (N=%d)", N_MOLS)); %[output:2bb27021]
xline(MAX_SEQ_LEN - 2, "r--", "最大系列長", LabelHorizontalAlignment="left"); %[output:2bb27021]
grid on; %[output:2bb27021]
%[text] --- SMILES Enumeration Data Augmentation (Bjerrum 2017: arXiv:1703.07076) ---
%[text] Save canonical SMILES set BEFORE augmentation.
%[text] - Used for novelty checks (Sections 4, 9): avoids inflating novelty by treating non-canonical duplicates as novel molecules.
%[text] - Used for property distribution plots (Section 9): reflects original data. \
smilesOriginal = smilesAll;
N_MOLS_ORIG    = N_MOLS;
if AUGMENT_FACTOR > 1 %[output:group:95fb29a4]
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
                rands(ri) = smilesAll(k);  % エラー時は正規 SMILES にフォールバック
            end
        end
        augBuf = [augBuf; unique(rands)]; %#ok<AGROW>
        logProgress(k, N_MOLS_ORIG, "SMILESオーグメンテーション中");
    end
    augBuf  = unique(augBuf);
    augBuf  = augBuf(~ismember(augBuf, smilesAll));  % 正規 SMILES の重複を除去
    smilesAll = [smilesAll; augBuf];
    N_MOLS    = numel(smilesAll);
    logInfo("オーグメンテーション後コーパス: %d系列 (%.1fx)", N_MOLS, N_MOLS / N_MOLS_ORIG);
else
    logInfo("AUGMENT_FACTOR=1: オーグメンテーション無効 (コーパス = %d尋一SMILES)", N_MOLS); %[output:9f43bdcd]
end %[output:group:95fb29a4]
%%
%[text] ## Section 2: 文字語彙の構築
logSection("R05", "Section 2: Character Vocabulary", "Research L4"); %[output:2ce2fd90]
%[text] **概念:** トークン化と特殊トークン。文字レベル言語モデルでは、コーパス内の各固有文字が1つの語彙トークンになる。語彙には、SMILES文字列には決して現れない3つの特殊トークンも含まれる:
%[text] - `START` (`"^"`): 全系列の先頭に付加する。生成の種
%[text] - `END` (`"$"`): 分子完了を示すために末尾に付加する。訓練はこの位置で損失を停止する
%[text] - `PAD` (`"_"`): ミニバッチ内で固定長行列を作るため、実際の系列終端以後を埋める。PAD 位置は損失関数からマスクされる \
%[text] **注:** ClとBrは語彙構築前に1文字プレースホルダー（LとR）へ置換される。純文字レベルでは'l'と'r'がどのトークンの後にもサンプリングされてしまい、意味のない系列を生成する。generateSmilesの出力でL-\>Cl, R-\>Brに戻る。
%[text] **前処理:** 2文字原子を単一文字プレースホルダーに置換。L = Cl（塩素）, R = Br（臭素）。
smilesProc = strrep(strrep(smilesAll, "Cl", "L"), "Br", "R");
%[text] num2cellは1xM char行を元素１文字の1xM cellに変換する。
%[text] 1x3のspecialChars行cellとhorzcat可能。
allCharsCell = num2cell(unique(char(strjoin(smilesProc, ""))));
specialChars  = {char(PAD_TOKEN), char(START_TOKEN), char(END_TOKEN)};
inSpecial     = cellfun(@(c) any(strcmp(c, specialChars)), allCharsCell);
vocabChars    = [specialChars, sort(allCharsCell(~inSpecial))];
VOCAB_SIZE    = numel(vocabChars);
%[text] SMILESトークンセット外の文字を警告する。
%[text] char(92) = バックスラッシュ（'\\'）。JSONエスケープ問題回避。
%[text] 'a' = 一部ChEMBL正規 SMILESで使用される芳香族ワイルドカード原子。RDKitでは有効。
SMILES_ALLOWED = {'B','C','N','O','P','S','F','I','L','R', ...
    'a','b','c','n','o','p','s', ...
    '#','=','-','+','.', ...
    '(',')', '[',']', ...
    '0','1','2','3','4','5','6','7','8','9', ...
    '@','/', char(92), '%','H'};
unexpectedChars = vocabChars(~ismember(vocabChars, [specialChars, SMILES_ALLOWED]));
if ~isempty(unexpectedChars) %[output:group:353290f9]
    logWarn("語彙に想定外の文字が含まれます: [%s] -- 生成品質が低下する可能性があります。", ... %[output:446c1e21]
        strjoin(string(unexpectedChars), " ")); %[output:446c1e21]
end %[output:group:353290f9]
char2idx = containers.Map(vocabChars, num2cell(1:VOCAB_SIZE));
idx2char  = containers.Map(num2cell(1:VOCAB_SIZE), vocabChars);
PAD_IDX   = char2idx(char(PAD_TOKEN));
START_IDX = char2idx(char(START_TOKEN));
END_IDX   = char2idx(char(END_TOKEN));
logInfo("語彙サイズ: %d文字", VOCAB_SIZE); %[output:8ca12a17]
logInfo("特殊トークン: PAD=%d  START=%d  END=%d", PAD_IDX, START_IDX, END_IDX); %[output:3e124aff]
%%
%[text] ## Section 3: バイグラムマルコフ連鎖 -- 単純な生成ベースライン
logSection("R05", "Section 3: Bigram Markov Chain -- A Simple Generative Baseline", "Research L4"); %[output:2a069078]
%[text] **概念:** n-gram言語モデル。深層学習以前は、系列生成はn-gramモデルに依存していた。バイグラム（n=2）モデルは次を推定する: P(c\_t | c\_{t-1}) = count(c\_{t-1}, c\_t) / count(c\_{t-1}) -- 各文字の確率は直前の1文字にのみ依存する。
%[text] SMILES生成では小規模データでも驚くほど有効である: 化学的に制約が小さい局所遷移が多いためである:
%[text] - '('の後はほぼ常に原子（C, N, O, S, ...）が来る
%[text] - '='または'\#'の後は必ず原子が来る（結合次数記述子）
%[text] - '\['の後は必ず原子記号が来る（括弧原子記法）これらの局所パターンは~200分子からでも学習可能。 \
%[text] **実装:**
%[text] 1. 各訓練系列内の全バイグラム(c\_{t-1}, c\_t)に対し transCount(c\_{t-1}, c\_t) に 1 加算。
%[text] 2. ラプラススムージング（alpha=0.1）で確率ゼロを回避。
%[text] 3. 各行を正規化して確率分布を得る。
%[text] 4. 生成: START をサンプリングし、transProb(current, :) を繰り返す。 \
%[text] **LSTM（Section 7-8）との比較、期待性能:**
%[text] - **Markov:** 訓練不要・カウント + 3 文法則; 文献期待 ~20-35%、この教材の実測 ~9% の有効率
%[text] - **LSTM:** 200 分子で ~60 秒訓練; ~5-15% の有効率（小規模データでアンダーフィット） \
%[text] 注意: 2 つの追加文法則（2c 環深度ガード、'a' ワイルドカードブロック）が必要。ないと環累積により Markov の有効率は 0% になる。
%[text] 訓練SMILESからバイグラム遷移カウント行列を構築する。
%[text] smilesProcを使用（Section 2 で作成済み）。
transCount = zeros(VOCAB_SIZE, VOCAB_SIZE, "double");
for mk = 1:N_MOLS
    s = char(smilesProc(mk));
    % 系列をエンコード: START + 文字 + END
    nChar  = numel(s);
    idxSeq = zeros(1, nChar + 2);
    idxSeq(1) = START_IDX;
    for ci = 1:nChar
        if isKey(char2idx, s(ci))
            idxSeq(ci + 1) = char2idx(s(ci));
        else
            idxSeq(ci + 1) = PAD_IDX;   % 未知文字 -> PAD
        end
    end
    idxSeq(end) = END_IDX;
    % 全連続ペアをカウント
    for ti = 1:numel(idxSeq) - 1
        c1 = idxSeq(ti);
        c2 = idxSeq(ti + 1);
        if c1 >= 1 && c1 <= VOCAB_SIZE && c2 >= 1 && c2 <= VOCAB_SIZE
            transCount(c1, c2) = transCount(c1, c2) + 1;
        end
    end
end
%[text] **ラプラススムージング:** 各セルにアルファ擬似カウントを加算する。
%[text] PADは終端吸収状態—自己ループとなり、前向に遷移しない。
LAPLACE_ALPHA    = 0.1;
transCountSmooth = transCount + LAPLACE_ALPHA;
transCountSmooth(PAD_IDX, :)          = 0;   % PADは遷移しない
transCountSmooth(PAD_IDX, PAD_IDX)    = 1;   % 正規化のための吸収状態
%[text] 行正規化して確率分布を得る。
rowSums   = sum(transCountSmooth, 2);
rowSums(rowSums == 0) = 1;          % 全ゼロ行へのガード
transProb = transCountSmooth ./ rowSums;
logInfo("マルコフモデル構築完了: %dx%d遷移テーブル (%d SMILESから, %dバイグラム)", ... %[output:group:12999937] %[output:918d7380]
    VOCAB_SIZE, VOCAB_SIZE, N_MOLS, round(sum(transCount(:)))); %[output:group:12999937] %[output:918d7380]
%[text] 主要SMILES文字の遷移ヒートマップを可視化する。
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
figure("Name", "R05 バイグラム遷移確率"); %[output:8db99ed6]
imagesc(subMatrix); %[output:8db99ed6]
colormap("hot");  colorbar; %[output:8db99ed6]
xticks(1:heatN);  xticklabels(heatLabels);  xtickangle(45); %[output:8db99ed6]
yticks(1:heatN);  yticklabels(heatLabels); %[output:8db99ed6]
xlabel("次の文字");  ylabel("現在の文字"); %[output:8db99ed6]
title(sprintf("バイグラム遷移確率（上位%d文字）", heatN)); %[output:8db99ed6]
%%
%[text] ## Section 4: マルコフモデルによる生成と評価
logSection("R05", "Section 4: Generate with Markov Model and Evaluate", "Research L4"); %[output:5e7d38d5]
%[text] **概念:** GuacaMol / MOSES 評価プロトコル。分子生成モデルの3つの標準指標（Brown et al. 2019, Polykovskiy et al. 2020）:
%[text] - 有効性 = RDKit で解析可能な生成 SMILES の割合
%[text] - 多様性 = 構造的に異なる有効 SMILES の割合
%[text] - 新規性 = 訓練セットにない固有の有効 SMILES の割合 \
%[text] **本番目標:** 有効性\>90%、多様性\>85%、新規性\>60%。マルコフベースラインの有効性は文献期待で ~20-35%、この教材の実測で ~9% —訓練時間ゼロのカウンティングモデルとしては上出来だが、本番目標には大きく及ばない。Section 7-8でLSTMも小規模データで不足する理由を示す。
N_MARKOV = N_GENERATED;   % LSTMと直接比較するために同じ件数
logInfo("バイグラムマルコフモデルで%d SMILESを生成中 ...", N_MARKOV); %[output:43b65124]
markovSmiles = strings(N_MARKOV, 1);
for mg = 1:N_MARKOV %[output:group:58968ca4]
    markovSmiles(mg) = generateSmilesMarkov(transProb, START_IDX, END_IDX, ...
        PAD_IDX, VOCAB_SIZE, MAX_SEQ_LEN, TEMPERATURE, idx2char, char2idx);
    logProgress(mg, N_MARKOV, "生成中 (Markov)"); %[output:755247d8]
end %[output:group:58968ca4]
%[text] RDKitで検証
logInfo("Markov SMILESをRDKitで検証中 ..."); %[output:5a1e9f82]
markovValid = false(N_MARKOV, 1);
for mg = 1:N_MARKOV %[output:group:27eb385d]
    try
        if strlength(markovSmiles(mg)) > 0
            markovValid(mg) = emk.mol.isValid(markovSmiles(mg));
        end
    catch
        markovValid(mg) = false;
    end
    logProgress(mg, N_MARKOV, "検証中 (Markov)"); %[output:44621eb7]
end %[output:group:27eb385d]
nMValid  = sum(markovValid);
mValidSm = markovSmiles(markovValid);
nMUnique = numel(unique(mValidSm));
nMNovel  = sum(~ismember(mValidSm, smilesOriginal));  % 正規 SMILES の訓練セットに対する新規性
logInfo("=== マルコフベースライン結果 (%d筆生成) ===", N_MARKOV); %[output:53cbb7d5]
logInfo("  有効性:   %d/%d  (%.1f%%)", nMValid, N_MARKOV, 100*nMValid/N_MARKOV); %[output:4a0ea72c]
logInfo("  多様性: %d/%d  (%.1f%%)", nMUnique, max(nMValid,1), ... %[output:group:7364070f] %[output:0689b894]
    100*nMUnique/max(nMValid,1)); %[output:group:7364070f] %[output:0689b894]
logInfo("  新規性:    %d/%d  (%.1f%%)", nMNovel, max(nMValid,1), ... %[output:group:4ebf9887] %[output:16cc4d44]
    100*nMNovel/max(nMValid,1)); %[output:group:4ebf9887] %[output:16cc4d44]
logInfo("  (本番目標: 有効性>90%%  多様性>85%%  新規性>60%%)"); %[output:755e4c19]
%[text] 有効性にかかわらず診断用のサンプルMarkov SMILESを表示
logInfo("サンプルMarkov SMILES（先頭5筆）:"); %[output:9391f3dd]
for mg_s = 1:min(5, N_MARKOV) %[output:group:91b70c3b]
    logInfo("  [%2d] %s", mg_s, markovSmiles(mg_s)); %[output:4a69d60d]
end %[output:group:91b70c3b]
if nMValid > 0 %[output:group:87190ac3]
    logInfo("最初の%d周の有効Markov SMILES:", min(5, nMValid)); %[output:0e20cc90]
    for mg = 1:min(5, nMValid)
        logInfo("  [%2d] %s", mg, mValidSm(mg)); %[output:6f98e3ab]
    end
end %[output:group:87190ac3]
%%
%[text] ## Section 5: マルコフ連鎖の限界 -- LSTMの動機付け
logSection("R05", "Section 5: Limits of the Markov Chain -- Motivation for LSTM", "Research L4"); %[output:1b9fd38c]
%[text] **概念:** 長距離依存問題。マルコフモデルは良好な局所精度（正しい原子間遷移）を達成するが、1文字を超える構造的制約に対して系統的に失敗する:
%[text] 1. 括弧対応（枝分かれ記法）薬物のSMILESはネストした枝分かれを持つ: CC(=O)O（酢酸）は2文字後に '(' を閉じる必要がある。バイグラムモデルは枝分かれが開いていることを「記憶」できない—直前の1文字しか知らない。文法則 4（括弧開いたまま ENDをブロック）は助けになるが、枝分かれは不正な位置で閉じることもある。
%[text] 2. 環閉鎖結合の対応。'C1CCCCC1'（シクロヘキサン）には: (a) 最初のCの後に数字1で環結合を開く; (b) ちょうど5つの原子を生成する; (c) 数字1を再利用して環結合を閉じる。この「メモリ」は7文字にまたがる—マルコフの限界を遥かに超える。
%[text] 3. 原子価の一貫性炭素は常に4結合を形成する。バイグラムは現在の炭素がこれまでのトークンで何結合を形成したかを数えられない。
%[text] 4. 芳香族ワイルドカード 'a'（語彙固有の問題）一部ChEMBL正規 SMILESは'a'を芳香族原子ワイルドカードとして使用する。'a'が訓練語彙にあると、バイグラムモデルは多くのコンテキストで次文字として配置することを学習するが、そのほとんどは無効。文法則 6（拡張）は'a'を全面禁止する。
%[text] 5. 環結合の累積。薬物のSMILESは環閉鎖数字1、6を頻繁に使用する。マルコフモデルは数字が複雑な縮合環システムで連続することを学習する。環深度限界なしでは、5、6の未閉鎖の環結合が累積し、規則 5 の 3 トークン強制閉鎖ウィンドウ内で全部閉じられなくなる。文法規則 2c は 3 つの環結合が既に開いているときに新たな環開口を制限する。 \
%[text] **解決策:** LSTM（Hochreiter & Schmidhuber 1997）は任意の距離にわたる文脈を蓄積する隠れ状態 h\_tを保持する。~10,000+分子では、LSTMは隠れ状態内で開いた括弧と環結合を暗黙的に数えられる（有効率\>90%）。
%[text] **重要な洞察:** マルコフは200分子で機能する—バイグラムカウントはデータ効率が良い。LSTMは500分子で失敗する—BPTTで長距離パターンを学習するにはより多くのサンプルが必要。本番LM（MolGPT, ChemGPT）は100万～1000万分子を使用する。
%[text] Markov生成SMILESの失敗モードを分析する
markovInvalid = markovSmiles(~markovValid);
logInfo("Markov失敗分析 (%d無効 / %d生成):", ... %[output:group:28fc818f] %[output:22588a82]
    numel(markovInvalid), N_MARKOV); %[output:group:28fc818f] %[output:22588a82]
if numel(markovInvalid) > 0 %[output:group:6781a653]
    nParenErr   = sum(cellfun(@(s) count(char(s), '(') ~= count(char(s), ')'), ...
        cellstr(markovInvalid)));
    nBracketErr = sum(cellfun(@(s) count(char(s), '[') ~= count(char(s), ']'), ...
        cellstr(markovInvalid)));
    % 環閉鎖不一致: 奇数回出現する数字は開かれたまま閉じられていない（または逆）。
    nRingErr = sum(cellfun(@(s) any(arrayfun(@(d) mod(count(char(s), char('0'+d)), 2) ~= 0, 1:9)), ...
        cellstr(markovInvalid)));
    nOtherErr = numel(markovInvalid) - nParenErr - nBracketErr - nRingErr;
    logInfo("  括弧不一致 '()':  %d / %d  (%.0f%%)", ... %[output:7db0ce48]
        nParenErr,   numel(markovInvalid), 100*nParenErr/numel(markovInvalid)); %[output:7db0ce48]
    logInfo("  角括弧不一致 '[]':     %d / %d  (%.0f%%)", ... %[output:3ae36f53]
        nBracketErr, numel(markovInvalid), 100*nBracketErr/numel(markovInvalid)); %[output:3ae36f53]
    logInfo("  環閉鎖数字不一致:  %d / %d  (%.0f%%)", ... %[output:42dfa20a]
        nRingErr,    numel(markovInvalid), 100*nRingErr/numel(markovInvalid)); %[output:42dfa20a]
    logInfo("  その他（原子価/原子/無効）: %d / %d  (%.0f%%)", ... %[output:125edc24]
        max(nOtherErr,0), numel(markovInvalid), 100*max(nOtherErr,0)/numel(markovInvalid)); %[output:125edc24]
end %[output:group:6781a653]
logInfo("次のステップ: Section 6-8でLSTM文字言語モデルを構築する。"); %[output:1fb35322]
%%
%[text] ## Section 6: エンコード・パディング・データ分割
logSection("R05", "Section 6: Encode, Pad, and Split", "Research L4"); %[output:05038af6]
%[text] **概念:** 因果言語モデルの目的関数。文字レベル言語モデルの訓練は「次トークン予測」タスクである。各系列 c\_1 c\_2 ... c\_T に対して:
%[text] - **入力:** `[START c_1 c_2 ... c_{T-1}]`（長さ T）
%[text] - **ターゲット:** `[c_1 c_2 c_3 ... c_T END]`（長さ T） \
%[text] 各位置 t で、モデルは1..tの文字を見てt+1を予測する。この「教師強制」は対数尤度目標: L = - sum\_t log P(c\_{t+1} | c\_1..c\_t) と等価。
%[text] パディングはPADトークンで全系列をMAX\_SEQ\_LENに延長する。損失関数はPAD位置をマスクし、勾配に寄与しないようにする。
encodedSeqs = cell(N_MOLS, 1);
for k = 1:N_MOLS
    s    = char(smilesProc(k));                % 語彙参照にはL/Rプレースホルダー形式を使用
    s    = s(1:min(end, MAX_SEQ_LEN - 2));     % 必要なら打ち切り
    idxs = arrayfun(@(c) char2idx(char(c)), s);
    encodedSeqs{k} = [START_IDX, idxs, END_IDX];
end
seqLengths = cellfun(@numel, encodedSeqs);
MAX_T      = max(seqLengths);
%[text] **MAX\_Tにパディング:** seqMatrixは\[N x MAX\_T\]
seqMatrix = ones(N_MOLS, MAX_T, "single") * PAD_IDX;
for k = 1:N_MOLS
    L = seqLengths(k);
    seqMatrix(k, 1:L) = single(encodedSeqs{k});
end
%[text] 入力 / ターゲットのシフト
X_seqMat = seqMatrix(:, 1:end-1);   % [N x SEQ_LEN]  入力
Y_seqMat = seqMatrix(:, 2:end);     % [N x SEQ_LEN]  ターゲット（1トークンシフト）
SEQ_LEN  = size(X_seqMat, 2);
logInfo("系列行列: %d x %d  (語彙=%d)", N_MOLS, SEQ_LEN, VOCAB_SIZE); %[output:779707a9]
%[text] 80/20 訓練・検証分割
rng(42);
perm    = randperm(N_MOLS);
n_train = round(0.8 * N_MOLS);
trainIdx = perm(1:n_train);
valIdx   = perm(n_train+1:end);
X_train = X_seqMat(trainIdx, :);
Y_train = Y_seqMat(trainIdx, :);
X_val   = X_seqMat(valIdx, :);
Y_val   = Y_seqMat(valIdx, :);
logInfo("分割: %d 訓練 / %d 検証", n_train, N_MOLS - n_train); %[output:956ea17a]
%%
%[text] ## Section 7: 文字レベルLSTMの定義と訓練
logSection("R05", "Section 7: Define and Train Character-Level LSTM", "Research L4"); %[output:747aa858]
%[text] **概念:** BPTT（時間方向逆伝播）。LSTMは系列を左から右に処理し、文脈を隠れ状態 h\_t とセル状態 c\_t に蓄積する。訓練中はBPTTがLSTMをTタイムステップに展開し、全ステップを通じて勾配を計算する。
%[text] アーキテクチャ（文字レベルSMILES LM）:
%[text] - `[VOCAB_SIZE x T x B]`（ワンホット）
%[text] - `lstmLayer(HIDDEN_SIZE, OutputMode="sequence")` -- 各 t で h\_t を出力: `[HIDDEN_SIZE x T x B]`
%[text] - `dropoutLayer(DROPOUT_RATE)`
%[text] - `fullyConnectedLayer(VOCAB_SIZE)`
%[text] - `softmaxLayer`
%[text] - `[VOCAB_SIZE x T x B]`（次トークン確率分布） \
%[text] **損失:** マスク付きクロスエントロピー -- PAD位置は平均から除外。
%[text] **警告:** 訓練サンプルが~n\_train（500分子コーパスで~400）だけの場合、このモデルは最小限の訓練/検証ギャップを示す（観測値: 150エポックで~0.02）。FDA薬SMILESはMW 3-2000+で高度に異質な環システムを持つため、LSTMは訓練系列を記憶するのでなく均一文字分布に収束する—これは過学習でなくアンダーフィットである。重要な教訓: 過パラメータ化（param/token \> 1）はデータ分布が高度に多様な場合、必ずしも過学習を保証しない。
%[text] **アーキテクチャ:** one-hot(V) -\> Embed(EMBED\_DIM) -\> LSTM(HIDDEN) -\> Dropout -\> FC(V) -\> Softmax
%[text] 埋め込みFC (VOCAB\_SIZE -\> EMBED\_DIM) は学習済み文字埋め込みとして機能する:
%[text] - 類似文字（原子C/N/O、芳香族 c/n/o、結合文字）を密な空間でグループ化
%[text] - 勾配フローの改善: LSTMはスパースな37ワンホットでなく密なEMBED\_DIMベクトルを受け取る
%[text] - 正味効果: 'C'と'c'が似たもの（共に炭素）と学習できる \
layers = [
    sequenceInputLayer(VOCAB_SIZE, Name="input")
    fullyConnectedLayer(EMBED_DIM, Name="embed")    % 学習済み文字埋め込み（活性化なし）
    lstmLayer(HIDDEN_SIZE, OutputMode="sequence", Name="lstm1")
    dropoutLayer(DROPOUT_RATE, Name="drop")
    fullyConnectedLayer(VOCAB_SIZE, Name="fc")
    softmaxLayer(Name="softmax")
];
net = dlnetwork(layers);
nParams = sum(cellfun(@numel, net.Learnables.Value));
logInfo("ネットワーク: Embed(%d->%d) + LSTM(%d) + FC -> softmax  |  パラメータ数: %d", ... %[output:group:32378cc3] %[output:2bc4d792]
    VOCAB_SIZE, EMBED_DIM, HIDDEN_SIZE, nParams); %[output:group:32378cc3] %[output:2bc4d792]
logInfo("訓練トークン対パラメータ比: %.2f  (>1 => 過パラメータ化)", ... %[output:group:0baf419e] %[output:5dba790a]
    nParams / (n_train * mean(seqLengths))); %[output:group:0baf419e] %[output:5dba790a]
%[text] --- カスタム訓練ループ ---
numBatches   = ceil(n_train / BATCH_SIZE);
avgG_sl      = [];
avgSqG_sl    = [];
iter_sl      = 0;
trainLossLog = zeros(N_EPOCHS, 1);
valLossLog   = zeros(N_EPOCHS, 1);
for epoch = 1:N_EPOCHS %[output:group:05543750]
    % 各エポックで訓練順序をシャッフル
    perm_e = randperm(n_train);
    X_shuf = X_train(perm_e, :);
    Y_shuf = Y_train(perm_e, :);
    epochLoss = 0;
    for b = 1:numBatches
        i1 = (b-1)*BATCH_SIZE + 1;
        i2 = min(b*BATCH_SIZE, n_train);
        Xb = X_shuf(i1:i2, :);   % [B x T]
        Yb = Y_shuf(i1:i2, :);   % [B x T]
        % ワンホットエンコード: [VOCAB_SIZE x T x B]
        dlX = dlarray(onehot_encode(Xb, VOCAB_SIZE), "CTB");
        iter_sl = iter_sl + 1;
        [lossVal, grads] = dlfeval(@modelLoss, net, dlX, Yb, PAD_IDX);
        % 勾配クリッピング: 損失スパイクを防ぐためテンソルごとのL2ノルムを制限
        for gi = 1:height(grads)
            gdata = extractdata(grads.Value{gi});
            nrm = sqrt(sum(gdata(:).^2));
            if nrm > GRAD_CLIP_NORM
                grads.Value{gi} = grads.Value{gi} * (GRAD_CLIP_NORM / nrm);
            end
        end
        epochLoss = epochLoss + extractdata(lossVal);
        % コサインLRアニーリング: LEARN_RATEからLEARN_RATE/20にN_EPOCHSで減衰
        lr_epoch = LEARN_RATE * (0.05 + 0.95 * 0.5 * (1 + cos(pi * (epoch-1) / N_EPOCHS)));
        [net, avgG_sl, avgSqG_sl] = adamupdate(net, grads, avgG_sl, avgSqG_sl, ...
            iter_sl, lr_epoch);
    end
    trainLossLog(epoch) = epochLoss / numBatches;
    % 検証損失（勾配なし）
    dlXv = dlarray(onehot_encode(X_val, VOCAB_SIZE), "CTB");
    valLossLog(epoch) = extractdata(dlfeval(@modelLoss, net, dlXv, Y_val, PAD_IDX));
    if mod(epoch, 10) == 0 || epoch == 1
        logInfo("エポック %3d/%d  train=%.4f  val=%.4f", ... %[output:1ca68ef1]
            epoch, N_EPOCHS, trainLossLog(epoch), valLossLog(epoch)); %[output:1ca68ef1]
    end
end %[output:group:05543750]
figure("Name", "R05 訓練カーブ"); %[output:7e4e2184]
plot(1:N_EPOCHS, trainLossLog, "b-", LineWidth=1.5, DisplayName="訓練"); %[output:7e4e2184]
hold on; %[output:7e4e2184]
plot(1:N_EPOCHS, valLossLog,   "r--", LineWidth=1.5, DisplayName="検証"); %[output:7e4e2184]
xlabel("エポック"); ylabel("クロスエントロピー損失"); %[output:7e4e2184]
title("文字レベルLSTM: val損失プラトーがデータスケール限界の主要証拠"); %[output:7e4e2184]
legend; grid on; %[output:7e4e2184]
%[text] **注意:** プラトー（val損失が約エポック30-50で改善しなくなる）が主要教育ポイント。有効率数値（Markov ~9%, LSTM ~5%）はN=300サンプルで約 4pp の差しかなく、境界的な差である（z は約 1.6〜2.0、p は約 0.04〜0.10 で実行ごとに変わり、95%CI は重なるか接する程度）。生の有効率ギャップを過度に解釈しないこと。損失カーブで判断する。
logInfo("訓練完了。最終train/val: %.4f / %.4f", ... %[output:group:692f1941] %[output:218b7ab0]
    trainLossLog(end), valLossLog(end)); %[output:group:692f1941] %[output:218b7ab0]
%%
%[text] ## Section 8: 温度サンプリングによるSMILES生成
logSection("R05", "Section 8: SMILES Generation by Temperature Sampling", "Research L4"); %[output:38f110ff]
%[text] **概念:** 自己回帰デコーディング。訓練後、新しいSMILESは1文字ずつ生成される:
%[text] 1. STARTトークンを入力し、LSTMの前向パスを実行する。
%[text] 2. 出力分布から次の文字をサンプリングする。
%[text] 3. サンプリングした文字を次の入力として利用する。
%[text] 4. ENDトークンのサンプリングまたはMAX\_SEQ\_LENに達するまで繰り返す。 \
%[text] 温度 T は探索 vs 活用のバランスを調節する: `P_T(c) = softmax( log P(c) / T )`
%[text] - T \< 1: 尖った分布 -- 保守的・無効文字が少ない
%[text] - T \> 1: 平坦な分布 -- 創造的だが無効 SMILES が増える \
%[text] **注:** 各生成ステップで増大するプレフィックスをLSTMに入力する（最後のトークンだけでなく）。これはO(T^2)だが正しい。HasStateInputs=trueのステートフルLSTMはO(T)。
%[text] **文法制約（拡張）:** generateSmiles() は 5 つのマスキング則を適用する:
%[text] - (1) 先頭位置マスク: 原子文字と `[` のみが最初のトークンとなれる。
%[text] - (2) 括弧/括弧深度: `)` は paren_depth=0 の時に禁止。`[` も同様。
%[text] - (3) 括弧内部マスク: `[ ]` 原子内部で `(` と `[` を禁止。
%[text] - (4) 未閉鎖の括弧がある間は END を禁止（t < maxLen-3）。
%[text] - (5) 強制閉鎖: maxLen-3 で開いた区切り文字を END 前に強制閉鎖する。 \
%[text] これらの則は最も一般的な無効パターンを排除する。構造的問題（芳香族原子価）にはより大きな訓練コーパスが必要。
logInfo("%d SMILESを生成中 (T=%.2f) ...", N_GENERATED, TEMPERATURE); %[output:0e08489c]
generatedSmiles = strings(N_GENERATED, 1);
for g = 1:N_GENERATED %[output:group:0e4261dd]
    generatedSmiles(g) = generateSmiles(net, START_IDX, END_IDX, PAD_IDX, ...
        VOCAB_SIZE, MAX_SEQ_LEN, TEMPERATURE, idx2char, char2idx);
    logProgress(g, N_GENERATED, "生成中 (RL前)"); %[output:13e73fdb]
end %[output:group:0e4261dd]
logInfo("生成SMILESのサンプル（先頭8筆）:"); %[output:2952c933]
for k = 1:min(8, N_GENERATED) %[output:group:6a6e25ec]
    logInfo("  [%3d] %s", k, generatedSmiles(k)); %[output:6a8f687a]
end %[output:group:6a6e25ec]
%%
%[text] ## Section 9: 有効性・多様性・新規性・物性分析
logSection("R05", "Section 9: Validity, Uniqueness, Novelty, and Property Analysis", "Research L4"); %[output:1afede67]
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
for k = 1:N_GENERATED %[output:group:6e49867c]
    try
        validGenMask(k) = emk.mol.isValid(generatedSmiles(k));
    catch
        validGenMask(k) = false;
    end
    logProgress(k, N_GENERATED, "検証中 (生成)"); %[output:0739813e]
end %[output:group:6e49867c]
validGenSmiles = generatedSmiles(validGenMask);
nValid   = sum(validGenMask);
nUnique  = numel(unique(validGenSmiles));
nNovel   = sum(~ismember(validGenSmiles, smilesOriginal));  % novelty vs canonical training set
logInfo("RL前生成 -- 合計 %d", N_GENERATED); %[output:86edf935]
logInfo("  有効性:    %d/%d  (%.1f%%)", nValid,  N_GENERATED, 100*nValid/N_GENERATED); %[output:280d883f]
logInfo("  多様性:  %d/%d  (%.1f%%)", nUnique, max(nValid,1), 100*nUnique/max(nValid,1)); %[output:56f5c080]
logInfo("  新規性:     %d/%d  (%.1f%%)", nNovel,  max(nValid,1), 100*nNovel/max(nValid,1)); %[output:3820efb1]
%[text] Property distribution: generated vs training
FEAT_NAMES = ["MolWt", "LogP"];
propsGen   = batchDescriptors(validGenSmiles(1:min(50,nValid)), FEAT_NAMES);
propsTrain = batchDescriptors(smilesOriginal, FEAT_NAMES);  % property dist of original molecules
if ~isempty(propsGen) && ~isempty(propsTrain) %[output:group:9bc4e9f1]
    figure("Name", "R05 Property Distribution (pre-RL)"); %[output:8f7ef563]
    titles = ["分子量", "LogP（脂溶性）"];
    units  = ["Da", "対数単位"];
    for fi = 1:numel(FEAT_NAMES)
        subplot(1, 2, fi); hold on; %[output:8f7ef563]
        histogram(propsTrain(:,fi), 20, Normalization="probability", ...
            FaceColor=[0.2 0.6 0.8], DisplayName="訓練");
        histogram(propsGen(:,fi),   20, Normalization="probability", ...
            FaceColor=[0.9 0.4 0.2], FaceAlpha=0.7, DisplayName="生成");
        xlabel(sprintf("%s (%s)", FEAT_NAMES(fi), units(fi)));
        ylabel("確率密度");
        title(titles(fi)); legend; grid on;
    end
    sgtitle("生成 vs 訓練: 物性分布 (RL前)"); %[output:8f7ef563]
end %[output:group:9bc4e9f1]
%%
%[text] ## Section 10: チェックポイント保存とまとめ
logSection("R05", "Section 10: Save Checkpoint and Summary", "Research L4"); %[output:4764bc2d]
%[text] **概念:** 訓練済みモデルのシリアライズ。訓練済みネットワークと語彙を保存することで: (a) 再訓練なしに新しいセッションで生成を再開できる。(b) REINFORCE微調整のためにR06 r06\_reinforce.mに転送できる。result/r05\_checkpoint.matに保存する -- 見つけやすい固定パス。(result/は.gitignore中。ファイルはリポジトリにコミットされない。)
%[text] Save trained model and vocabulary for use by R06
CHECKPOINT = "result/r05_checkpoint.mat";
if ~isfolder("result"); mkdir("result"); end
save(CHECKPOINT, ...
    "net", "char2idx", "idx2char", "VOCAB_SIZE", "MAX_SEQ_LEN", ...
    "START_IDX", "END_IDX", "PAD_IDX", "HIDDEN_SIZE", "TEMPERATURE", ...
    "smilesAll", "smilesProc", "X_train", "Y_train", "X_val", "Y_val");
logInfo("チェックポイント保存完了 -> %s", CHECKPOINT); %[output:82a7fcd8]
logInfo("  R06で読み込む: load(""result/r05_checkpoint.mat"")"); %[output:791b211d]
%[text] --- Summary -------------------------------------------------------
logInfo("=== R05 まとめ ==="); %[output:016a993f]
logInfo("コーパス:         %d分子 有効FDA薬SMILES (拡張後 %d分子で訓練)", N_MOLS_ORIG, N_MOLS); %[output:30bf22a8]
logInfo("語彙:     %d文字  |  最大系列長: %d", VOCAB_SIZE, MAX_T); %[output:7ee6f01a]
logInfo("損失プラトー:   val=%.4f (エポック%d+)  --  ランダムベースライン=%.4f  (パープレキシティ=%.1f)", ... %[output:group:2bb4744e] %[output:62de69f6]
    min(valLossLog), find(valLossLog == min(valLossLog), 1), ... %[output:62de69f6]
    log(VOCAB_SIZE), exp(min(valLossLog))); %[output:group:2bb4744e] %[output:62de69f6]
logInfo("--- 生成指標 (N=%dずつ; 二項型SE~%.1f%%)", N_GENERATED, ... %[output:group:5d38d4d8] %[output:1ef8bd0c]
    100*sqrt(0.10*0.90/N_GENERATED)); %[output:group:5d38d4d8] %[output:1ef8bd0c]
if exist("nMValid", "var") %[output:group:800bafb8]
    logInfo("マルコフモデル:   有効性=%.1f%%  多様性=%.1f%%  新規性=%.1f%%", ... %[output:258009b5]
        100*nMValid/N_MARKOV, 100*nMUnique/max(nMValid,1), 100*nMNovel/max(nMValid,1)); %[output:258009b5]
else
    logInfo("マルコフモデル:   (Section 3-5を先に実行してください)");
end %[output:group:800bafb8]
logInfo("LSTMモデル:     有効性=%.1f%%  多様性=%.1f%%  新規性=%.1f%%", ... %[output:group:8ae7978a] %[output:88db08b4]
    100*nValid/N_GENERATED, 100*nUnique/max(nValid,1), 100*nNovel/max(nValid,1)); %[output:group:8ae7978a] %[output:88db08b4]
logInfo("警告: N=%dでは有効率ギャップは統計的に有意ではない (p~0.10)", N_GENERATED); %[output:0ced4830]
logInfo("  --> 損失プラトーが信頼できる証拠。有効率数値は参考値にすぎない。"); %[output:0afaaf2d]
logInfo("アーキテクチャ:   LSTM(%d) -> Dropout(%.2f) -> FC(%d) -> Softmax", ... %[output:group:4982ed43] %[output:0fbf1450]
    HIDDEN_SIZE, DROPOUT_RATE, VOCAB_SIZE); %[output:group:4982ed43] %[output:0fbf1450]
logInfo("パラメータ数:     %d  (%d訓練トークンに対し過パラメータ化)", ... %[output:group:4b9de33b] %[output:93bc424e]
    nParams, n_train * round(mean(seqLengths))); %[output:group:4b9de33b] %[output:93bc424e]
logInfo("---"); %[output:835ea5f8]
logInfo("重要な教訓:"); %[output:2beeb9ee]
logInfo("  1. 主要証拠: val損失が早期にプラトー -- LSTMは数百分子ではSMILES文法を学習できない"); %[output:34d2e8df]
logInfo("     (エポック数ではなくデータスケールのボトルネック。コードのバグではない)"); %[output:02aa3d3d]
logInfo("  2. 有効率ギャップ（Markov vs LSTM）は参考値だが、N=300で統計的に有意ではない"); %[output:099321a0]
logInfo("     有効率数値でなく損失カーブで判断すること"); %[output:74850158]
logInfo("  3. 帰納バイアス（Markov: 局所遷移）は小さなNで表現力を上回る"); %[output:4753480e]
logInfo("  4. 本番モデル（REINVENT, MolGPT）は10^6-10^7分子を使用する"); %[output:642bae52]
logInfo("  5. 次のステップ -> R06: REINFORCE微調整で報酬駆動改善を探索する"); %[output:64d3368c]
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
%[text] Aromatic wildcard 'a' cannot be generated correctly without ring-aromaticity
%[text] context tracking.  Pre-compute its index so it can be suppressed each step.
aWildcardIdx = 0;
if isKey(char2idx, 'a'); aWildcardIdx = char2idx('a'); end
%[text] Maximum simultaneous open ring bonds.  Drug SMILES rarely exceed 3;
%[text] without this limit the Markov model accumulates 5-6 open ring bonds
%[text] that cannot all close before maxLen, producing 0% validity.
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
%[text] AUTOREGRESSIVE SMILES GENERATION with temperature sampling and extended
%[text] grammar constraints.  Feeds growing prefix to LSTM; O(T^2) but correct.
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
%[text] Aromatic atoms excluded: Rule 6 redirects them to aliphatic equivalents,
%[text] so they must also be excluded from valid first-position characters.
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
%[text] Tracking aromatic ring context is complex; instead we redirect their probability
%[text] mass to the aliphatic equivalent at generation time.  This keeps ring-notation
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
%[output:29247eca]
%   data: {"dataType":"text","outputData":{"text":"[12:35:32][INFO]  --- R05 | Section 0: Setup and Configuration  [Research L4] ---\n","truncated":false}}
%---
%[output:0e868305]
%   data: {"dataType":"text","outputData":{"text":"[12:35:36][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:389c68d9]
%   data: {"dataType":"text","outputData":{"text":"[12:35:36][INFO]  ツールボックス: Deep Learning=1\n","truncated":false}}
%---
%[output:3a55f118]
%   data: {"dataType":"text","outputData":{"text":"[12:35:36][INFO]  R05: セットアップ完了 (HIDDEN=128  EPOCHS=150  TEMP=0.80  AUG=1x)\n","truncated":false}}
%---
%[output:86fa8076]
%   data: {"dataType":"text","outputData":{"text":"[12:35:39][INFO]  --- R05 | Section 1: Load SMILES Corpus  [Research L4] ---\n","truncated":false}}
%---
%[output:7cc6d99e]
%   data: {"dataType":"text","outputData":{"text":"[12:35:40][INFO]  Local fda_drugs.csv:          200 行\n","truncated":false}}
%---
%[output:006dc95d]
%   data: {"dataType":"text","outputData":{"text":"[12:35:40][INFO]  コーパス 201-500: FDA薬 + ChEMBL承認薬のみ使用\n","truncated":false}}
%---
%[output:6ecffe93]
%   data: {"dataType":"text","outputData":{"text":"[12:35:40][INFO]    (everyday\/forensic除外 -- ドメイン混合は小規模Nのモデルを劣化する)\n","truncated":false}}
%---
%[output:2e7d9a50]
%   data: {"dataType":"text","outputData":{"text":"[12:35:40][INFO]  ローカルコーパス: 200 SMILES (ChEMBL取得前)\n","truncated":false}}
%---
%[output:4c2af4cc]
%   data: {"dataType":"text","outputData":{"text":"[12:35:40][INFO]  ChEMBLキャッシュヒット: 450 \/ 865 行読み込み\n","truncated":false}}
%---
%[output:095e7494]
%   data: {"dataType":"text","outputData":{"text":"[12:35:40][INFO]  重複除去後: 649 尋一SMILES\n","truncated":false}}
%---
%[output:0d4c7250]
%   data: {"dataType":"text","outputData":{"text":"[12:35:40][INFO]  訓練用コーパス: 500 (目標=500)\n","truncated":false}}
%---
%[output:86aa5191]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   0% (  1\/500) SMILES検証中\r[----------]   0% (  2\/500) SMILES検証中\r[----------]   1% (  3\/500) SMILES検証中\r[----------]   1% (  4\/500) SMILES検証中\r[----------]   1% (  5\/500) SMILES検証中\r[----------]   1% (  6\/500) SMILES検証中\r[----------]   1% (  7\/500) SMILES検証中\r[----------]   2% (  8\/500) SMILES検証中\r[----------]   2% (  9\/500) SMILES検証中\r[----------]   2% ( 10\/500) SMILES検証中\r[----------]   2% ( 11\/500) SMILES検証中\r[----------]   2% ( 12\/500) SMILES検証中\r[----------]   3% ( 13\/500) SMILES検証中\r[----------]   3% ( 14\/500) SMILES検証中\r[----------]   3% ( 15\/500) SMILES検証中\r[----------]   3% ( 16\/500) SMILES検証中\r[----------]   3% ( 17\/500) SMILES検証中\r[----------]   4% ( 18\/500) SMILES検証中\r[----------]   4% ( 19\/500) SMILES検証中\r[----------]   4% ( 20\/500) SMILES検証中\r[----------]   4% ( 21\/500) SMILES検証中\r[----------]   4% ( 22\/500) SMILES検証中\r[----------]   5% ( 23\/500) SMILES検証中\r[----------]   5% ( 24\/500) SMILES検証中\r[#---------]   5% ( 25\/500) SMILES検証中\r[#---------]   5% ( 26\/500) SMILES検証中\r[#---------]   5% ( 27\/500) SMILES検証中\r[#---------]   6% ( 28\/500) SMILES検証中\r[#---------]   6% ( 29\/500) SMILES検証中\r[#---------]   6% ( 30\/500) SMILES検証中\r[#---------]   6% ( 31\/500) SMILES検証中\r[#---------]   6% ( 32\/500) SMILES検証中\r[#---------]   7% ( 33\/500) SMILES検証中\r[#---------]   7% ( 34\/500) SMILES検証中\r[#---------]   7% ( 35\/500) SMILES検証中\r[#---------]   7% ( 36\/500) SMILES検証中\r[#---------]   7% ( 37\/500) SMILES検証中\r[#---------]   8% ( 38\/500) SMILES検証中\r[#---------]   8% ( 39\/500) SMILES検証中\r[#---------]   8% ( 40\/500) SMILES検証中\r[#---------]   8% ( 41\/500) SMILES検証中\r[#---------]   8% ( 42\/500) SMILES検証中\r[#---------]   9% ( 43\/500) SMILES検証中\r[#---------]   9% ( 44\/500) SMILES検証中\r[#---------]   9% ( 45\/500) SMILES検証中\r[#---------]   9% ( 46\/500) SMILES検証中\r[#---------]   9% ( 47\/500) SMILES検証中\r[#---------]  10% ( 48\/500) SMILES検証中\r[#---------]  10% ( 49\/500) SMILES検証中\r[#---------]  10% ( 50\/500) SMILES検証中\r[#---------]  10% ( 51\/500) SMILES検証中\r[#---------]  10% ( 52\/500) SMILES検証中\r[#---------]  11% ( 53\/500) SMILES検証中\r[#---------]  11% ( 54\/500) SMILES検証中\r[#---------]  11% ( 55\/500) SMILES検証中\r[#---------]  11% ( 56\/500) SMILES検証中\r[#---------]  11% ( 57\/500) SMILES検証中\r[#---------]  12% ( 58\/500) SMILES検証中\r[#---------]  12% ( 59\/500) SMILES検証中\r[#---------]  12% ( 60\/500) SMILES検証中\r[#---------]  12% ( 61\/500) SMILES検証中\r[#---------]  12% ( 62\/500) SMILES検証中\r[#---------]  13% ( 63\/500) SMILES検証中\r[#---------]  13% ( 64\/500) SMILES検証中\r[#---------]  13% ( 65\/500) SMILES検証中\r[#---------]  13% ( 66\/500) SMILES検証中\r[#---------]  13% ( 67\/500) SMILES検証中\r[#---------]  14% ( 68\/500) SMILES検証中\r[#---------]  14% ( 69\/500) SMILES検証中\r[#---------]  14% ( 70\/500) SMILES検証中\r[#---------]  14% ( 71\/500) SMILES検証中\r[#---------]  14% ( 72\/500) SMILES検証中\r[#---------]  15% ( 73\/500) SMILES検証中\r[#---------]  15% ( 74\/500) SMILES検証中\r[##--------]  15% ( 75\/500) SMILES検証中\r[##--------]  15% ( 76\/500) SMILES検証中\r[##--------]  15% ( 77\/500) SMILES検証中\r[##--------]  16% ( 78\/500) SMILES検証中\r[##--------]  16% ( 79\/500) SMILES検証中\r[##--------]  16% ( 80\/500) SMILES検証中\r[##--------]  16% ( 81\/500) SMILES検証中\r[##--------]  16% ( 82\/500) SMILES検証中\r[##--------]  17% ( 83\/500) SMILES検証中\r[##--------]  17% ( 84\/500) SMILES検証中\r[##--------]  17% ( 85\/500) SMILES検証中\r[##--------]  17% ( 86\/500) SMILES検証中\r[##--------]  17% ( 87\/500) SMILES検証中\r[##--------]  18% ( 88\/500) SMILES検証中\r[##--------]  18% ( 89\/500) SMILES検証中\r[##--------]  18% ( 90\/500) SMILES検証中\r[##--------]  18% ( 91\/500) SMILES検証中\r[##--------]  18% ( 92\/500) SMILES検証中\r[##--------]  19% ( 93\/500) SMILES検証中\r[##--------]  19% ( 94\/500) SMILES検証中\r[##--------]  19% ( 95\/500) SMILES検証中\r[##--------]  19% ( 96\/500) SMILES検証中\r[##--------]  19% ( 97\/500) SMILES検証中\r[##--------]  20% ( 98\/500) SMILES検証中\r[##--------]  20% ( 99\/500) SMILES検証中\r[##--------]  20% (100\/500) SMILES検証中\r[##--------]  20% (101\/500) SMILES検証中\r[##--------]  20% (102\/500) SMILES検証中\r[##--------]  21% (103\/500) SMILES検証中\r[##--------]  21% (104\/500) SMILES検証中\r[##--------]  21% (105\/500) SMILES検証中\r[##--------]  21% (106\/500) SMILES検証中\r[##--------]  21% (107\/500) SMILES検証中\r[##--------]  22% (108\/500) SMILES検証中\r[##--------]  22% (109\/500) SMILES検証中\r[##--------]  22% (110\/500) SMILES検証中\r[##--------]  22% (111\/500) SMILES検証中\r[##--------]  22% (112\/500) SMILES検証中\r[##--------]  23% (113\/500) SMILES検証中\r[##--------]  23% (114\/500) SMILES検証中\r[##--------]  23% (115\/500) SMILES検証中\r[##--------]  23% (116\/500) SMILES検証中\r[##--------]  23% (117\/500) SMILES検証中\r[##--------]  24% (118\/500) SMILES検証中\r[##--------]  24% (119\/500) SMILES検証中\r[##--------]  24% (120\/500) SMILES検証中\r[##--------]  24% (121\/500) SMILES検証中\r[##--------]  24% (122\/500) SMILES検証中\r[##--------]  25% (123\/500) SMILES検証中\r[##--------]  25% (124\/500) SMILES検証中\r[###-------]  25% (125\/500) SMILES検証中\r[###-------]  25% (126\/500) SMILES検証中\r[###-------]  25% (127\/500) SMILES検証中\r[###-------]  26% (128\/500) SMILES検証中\r[###-------]  26% (129\/500) SMILES検証中\r[###-------]  26% (130\/500) SMILES検証中\r[###-------]  26% (131\/500) SMILES検証中\r[###-------]  26% (132\/500) SMILES検証中\r[###-------]  27% (133\/500) SMILES検証中\r[###-------]  27% (134\/500) SMILES検証中\r[###-------]  27% (135\/500) SMILES検証中\r[###-------]  27% (136\/500) SMILES検証中\r[###-------]  27% (137\/500) SMILES検証中\r[###-------]  28% (138\/500) SMILES検証中\r[###-------]  28% (139\/500) SMILES検証中\r[###-------]  28% (140\/500) SMILES検証中\r[###-------]  28% (141\/500) SMILES検証中\r[###-------]  28% (142\/500) SMILES検証中\r[###-------]  29% (143\/500) SMILES検証中\r[###-------]  29% (144\/500) SMILES検証中\r[###-------]  29% (145\/500) SMILES検証中\r[###-------]  29% (146\/500) SMILES検証中\r[###-------]  29% (147\/500) SMILES検証中\r[###-------]  30% (148\/500) SMILES検証中\r[###-------]  30% (149\/500) SMILES検証中\r[###-------]  30% (150\/500) SMILES検証中\r[###-------]  30% (151\/500) SMILES検証中\r[###-------]  30% (152\/500) SMILES検証中\r[###-------]  31% (153\/500) SMILES検証中\r[###-------]  31% (154\/500) SMILES検証中\r[###-------]  31% (155\/500) SMILES検証中\r[###-------]  31% (156\/500) SMILES検証中\r[###-------]  31% (157\/500) SMILES検証中\r[###-------]  32% (158\/500) SMILES検証中\r[###-------]  32% (159\/500) SMILES検証中\r[###-------]  32% (160\/500) SMILES検証中\r[###-------]  32% (161\/500) SMILES検証中\r[###-------]  32% (162\/500) SMILES検証中\r[###-------]  33% (163\/500) SMILES検証中\r[###-------]  33% (164\/500) SMILES検証中\r[###-------]  33% (165\/500) SMILES検証中\r[###-------]  33% (166\/500) SMILES検証中\r[###-------]  33% (167\/500) SMILES検証中\r[###-------]  34% (168\/500) SMILES検証中\r[###-------]  34% (169\/500) SMILES検証中\r[###-------]  34% (170\/500) SMILES検証中\r[###-------]  34% (171\/500) SMILES検証中\r[###-------]  34% (172\/500) SMILES検証中\r[###-------]  35% (173\/500) SMILES検証中\r[###-------]  35% (174\/500) SMILES検証中\r[####------]  35% (175\/500) SMILES検証中\r[####------]  35% (176\/500) SMILES検証中\r[####------]  35% (177\/500) SMILES検証中\r[####------]  36% (178\/500) SMILES検証中\r[####------]  36% (179\/500) SMILES検証中\r[####------]  36% (180\/500) SMILES検証中\r[####------]  36% (181\/500) SMILES検証中\r[####------]  36% (182\/500) SMILES検証中\r[####------]  37% (183\/500) SMILES検証中\r[####------]  37% (184\/500) SMILES検証中\r[####------]  37% (185\/500) SMILES検証中\r[####------]  37% (186\/500) SMILES検証中\r[####------]  37% (187\/500) SMILES検証中\r[####------]  38% (188\/500) SMILES検証中\r[####------]  38% (189\/500) SMILES検証中\r[####------]  38% (190\/500) SMILES検証中\r[####------]  38% (191\/500) SMILES検証中\r[####------]  38% (192\/500) SMILES検証中\r[####------]  39% (193\/500) SMILES検証中\r[####------]  39% (194\/500) SMILES検証中\r[####------]  39% (195\/500) SMILES検証中\r[####------]  39% (196\/500) SMILES検証中\r[####------]  39% (197\/500) SMILES検証中\r[####------]  40% (198\/500) SMILES検証中\r[####------]  40% (199\/500) SMILES検証中\r[####------]  40% (200\/500) SMILES検証中\r[####------]  40% (201\/500) SMILES検証中\r[####------]  40% (202\/500) SMILES検証中\r[####------]  41% (203\/500) SMILES検証中\r[####------]  41% (204\/500) SMILES検証中\r[####------]  41% (205\/500) SMILES検証中\r[####------]  41% (206\/500) SMILES検証中\r[####------]  41% (207\/500) SMILES検証中\r[####------]  42% (208\/500) SMILES検証中\r[####------]  42% (209\/500) SMILES検証中\r[####------]  42% (210\/500) SMILES検証中\r[####------]  42% (211\/500) SMILES検証中\r[####------]  42% (212\/500) SMILES検証中\r[####------]  43% (213\/500) SMILES検証中\r[####------]  43% (214\/500) SMILES検証中\r[####------]  43% (215\/500) SMILES検証中\r[####------]  43% (216\/500) SMILES検証中\r[####------]  43% (217\/500) SMILES検証中\r[####------]  44% (218\/500) SMILES検証中\r[####------]  44% (219\/500) SMILES検証中\r[####------]  44% (220\/500) SMILES検証中\r[####------]  44% (221\/500) SMILES検証中\r[####------]  44% (222\/500) SMILES検証中\r[####------]  45% (223\/500) SMILES検証中\r[####------]  45% (224\/500) SMILES検証中\r[#####-----]  45% (225\/500) SMILES検証中\r[#####-----]  45% (226\/500) SMILES検証中\r[#####-----]  45% (227\/500) SMILES検証中\r[#####-----]  46% (228\/500) SMILES検証中\r[#####-----]  46% (229\/500) SMILES検証中\r[#####-----]  46% (230\/500) SMILES検証中\r[#####-----]  46% (231\/500) SMILES検証中\r[#####-----]  46% (232\/500) SMILES検証中\r[#####-----]  47% (233\/500) SMILES検証中\r[#####-----]  47% (234\/500) SMILES検証中\r[#####-----]  47% (235\/500) SMILES検証中\r[#####-----]  47% (236\/500) SMILES検証中\r[#####-----]  47% (237\/500) SMILES検証中\r[#####-----]  48% (238\/500) SMILES検証中\r[#####-----]  48% (239\/500) SMILES検証中\r[#####-----]  48% (240\/500) SMILES検証中\r[#####-----]  48% (241\/500) SMILES検証中\r[#####-----]  48% (242\/500) SMILES検証中\r[#####-----]  49% (243\/500) SMILES検証中\r[#####-----]  49% (244\/500) SMILES検証中\r[#####-----]  49% (245\/500) SMILES検証中\r[#####-----]  49% (246\/500) SMILES検証中\r[#####-----]  49% (247\/500) SMILES検証中\r[#####-----]  50% (248\/500) SMILES検証中\r[#####-----]  50% (249\/500) SMILES検証中\r[#####-----]  50% (250\/500) SMILES検証中\r[#####-----]  50% (251\/500) SMILES検証中\r[#####-----]  50% (252\/500) SMILES検証中\r[#####-----]  51% (253\/500) SMILES検証中\r[#####-----]  51% (254\/500) SMILES検証中\r[#####-----]  51% (255\/500) SMILES検証中\r[#####-----]  51% (256\/500) SMILES検証中\r[#####-----]  51% (257\/500) SMILES検証中\r[#####-----]  52% (258\/500) SMILES検証中\r[#####-----]  52% (259\/500) SMILES検証中\r[#####-----]  52% (260\/500) SMILES検証中\r[#####-----]  52% (261\/500) SMILES検証中\r[#####-----]  52% (262\/500) SMILES検証中\r[#####-----]  53% (263\/500) SMILES検証中\r[#####-----]  53% (264\/500) SMILES検証中\r[#####-----]  53% (265\/500) SMILES検証中\r[#####-----]  53% (266\/500) SMILES検証中\r[#####-----]  53% (267\/500) SMILES検証中\r[#####-----]  54% (268\/500) SMILES検証中\r[#####-----]  54% (269\/500) SMILES検証中\r[#####-----]  54% (270\/500) SMILES検証中\r[#####-----]  54% (271\/500) SMILES検証中\r[#####-----]  54% (272\/500) SMILES検証中\r[#####-----]  55% (273\/500) SMILES検証中\r[#####-----]  55% (274\/500) SMILES検証中\r[######----]  55% (275\/500) SMILES検証中\r[######----]  55% (276\/500) SMILES検証中\r[######----]  55% (277\/500) SMILES検証中\r[######----]  56% (278\/500) SMILES検証中\r[######----]  56% (279\/500) SMILES検証中\r[######----]  56% (280\/500) SMILES検証中\r[######----]  56% (281\/500) SMILES検証中\r[######----]  56% (282\/500) SMILES検証中\r[######----]  57% (283\/500) SMILES検証中\r[######----]  57% (284\/500) SMILES検証中\r[######----]  57% (285\/500) SMILES検証中\r[######----]  57% (286\/500) SMILES検証中\r[######----]  57% (287\/500) SMILES検証中\r[######----]  58% (288\/500) SMILES検証中\r[######----]  58% (289\/500) SMILES検証中\r[######----]  58% (290\/500) SMILES検証中\r[######----]  58% (291\/500) SMILES検証中\r[######----]  58% (292\/500) SMILES検証中\r[######----]  59% (293\/500) SMILES検証中\r[######----]  59% (294\/500) SMILES検証中\r[######----]  59% (295\/500) SMILES検証中\r[######----]  59% (296\/500) SMILES検証中\r[######----]  59% (297\/500) SMILES検証中\r[######----]  60% (298\/500) SMILES検証中\r[######----]  60% (299\/500) SMILES検証中\r[######----]  60% (300\/500) SMILES検証中\r[######----]  60% (301\/500) SMILES検証中\r[######----]  60% (302\/500) SMILES検証中\r[######----]  61% (303\/500) SMILES検証中\r[######----]  61% (304\/500) SMILES検証中\r[######----]  61% (305\/500) SMILES検証中\r[######----]  61% (306\/500) SMILES検証中\r[######----]  61% (307\/500) SMILES検証中\r[######----]  62% (308\/500) SMILES検証中\r[######----]  62% (309\/500) SMILES検証中\r[######----]  62% (310\/500) SMILES検証中\r[######----]  62% (311\/500) SMILES検証中\r[######----]  62% (312\/500) SMILES検証中\r[######----]  63% (313\/500) SMILES検証中\r[######----]  63% (314\/500) SMILES検証中\r[######----]  63% (315\/500) SMILES検証中\r[######----]  63% (316\/500) SMILES検証中\r[######----]  63% (317\/500) SMILES検証中\r[######----]  64% (318\/500) SMILES検証中\r[######----]  64% (319\/500) SMILES検証中\r[######----]  64% (320\/500) SMILES検証中\r[######----]  64% (321\/500) SMILES検証中\r[######----]  64% (322\/500) SMILES検証中\r[######----]  65% (323\/500) SMILES検証中\r[######----]  65% (324\/500) SMILES検証中\r[#######---]  65% (325\/500) SMILES検証中\r[#######---]  65% (326\/500) SMILES検証中\r[#######---]  65% (327\/500) SMILES検証中\r[#######---]  66% (328\/500) SMILES検証中\r[#######---]  66% (329\/500) SMILES検証中\r[#######---]  66% (330\/500) SMILES検証中\r[#######---]  66% (331\/500) SMILES検証中\r[#######---]  66% (332\/500) SMILES検証中\r[#######---]  67% (333\/500) SMILES検証中\r[#######---]  67% (334\/500) SMILES検証中\r[#######---]  67% (335\/500) SMILES検証中\r[#######---]  67% (336\/500) SMILES検証中\r[#######---]  67% (337\/500) SMILES検証中\r[#######---]  68% (338\/500) SMILES検証中\r[#######---]  68% (339\/500) SMILES検証中\r[#######---]  68% (340\/500) SMILES検証中\r[#######---]  68% (341\/500) SMILES検証中\r[#######---]  68% (342\/500) SMILES検証中\r[#######---]  69% (343\/500) SMILES検証中\r[#######---]  69% (344\/500) SMILES検証中\r[#######---]  69% (345\/500) SMILES検証中\r[#######---]  69% (346\/500) SMILES検証中\r[#######---]  69% (347\/500) SMILES検証中\r[#######---]  70% (348\/500) SMILES検証中\r[#######---]  70% (349\/500) SMILES検証中\r[#######---]  70% (350\/500) SMILES検証中\r[#######---]  70% (351\/500) SMILES検証中\r[#######---]  70% (352\/500) SMILES検証中\r[#######---]  71% (353\/500) SMILES検証中\r[#######---]  71% (354\/500) SMILES検証中\r[#######---]  71% (355\/500) SMILES検証中\r[#######---]  71% (356\/500) SMILES検証中\r[#######---]  71% (357\/500) SMILES検証中\r[#######---]  72% (358\/500) SMILES検証中\r[#######---]  72% (359\/500) SMILES検証中\r[#######---]  72% (360\/500) SMILES検証中\r[#######---]  72% (361\/500) SMILES検証中\r[#######---]  72% (362\/500) SMILES検証中\r[#######---]  73% (363\/500) SMILES検証中\r[#######---]  73% (364\/500) SMILES検証中\r[#######---]  73% (365\/500) SMILES検証中\r[#######---]  73% (366\/500) SMILES検証中\r[#######---]  73% (367\/500) SMILES検証中\r[#######---]  74% (368\/500) SMILES検証中\r[#######---]  74% (369\/500) SMILES検証中\r[#######---]  74% (370\/500) SMILES検証中\r[#######---]  74% (371\/500) SMILES検証中\r[#######---]  74% (372\/500) SMILES検証中\r[#######---]  75% (373\/500) SMILES検証中\r[#######---]  75% (374\/500) SMILES検証中\r[########--]  75% (375\/500) SMILES検証中\r[########--]  75% (376\/500) SMILES検証中\r[########--]  75% (377\/500) SMILES検証中\r[########--]  76% (378\/500) SMILES検証中\r[########--]  76% (379\/500) SMILES検証中\r[########--]  76% (380\/500) SMILES検証中\r[########--]  76% (381\/500) SMILES検証中\r[########--]  76% (382\/500) SMILES検証中\r[########--]  77% (383\/500) SMILES検証中\r[########--]  77% (384\/500) SMILES検証中\r[########--]  77% (385\/500) SMILES検証中\r[########--]  77% (386\/500) SMILES検証中\r[########--]  77% (387\/500) SMILES検証中\r[########--]  78% (388\/500) SMILES検証中\r[########--]  78% (389\/500) SMILES検証中\r[########--]  78% (390\/500) SMILES検証中\r[########--]  78% (391\/500) SMILES検証中\r[########--]  78% (392\/500) SMILES検証中\r[########--]  79% (393\/500) SMILES検証中\r[########--]  79% (394\/500) SMILES検証中\r[########--]  79% (395\/500) SMILES検証中\r[########--]  79% (396\/500) SMILES検証中\r[########--]  79% (397\/500) SMILES検証中\r[########--]  80% (398\/500) SMILES検証中\r[########--]  80% (399\/500) SMILES検証中\r[########--]  80% (400\/500) SMILES検証中\r[########--]  80% (401\/500) SMILES検証中\r[########--]  80% (402\/500) SMILES検証中\r[########--]  81% (403\/500) SMILES検証中\r[########--]  81% (404\/500) SMILES検証中\r[########--]  81% (405\/500) SMILES検証中\r[########--]  81% (406\/500) SMILES検証中\r[########--]  81% (407\/500) SMILES検証中\r[########--]  82% (408\/500) SMILES検証中\r[########--]  82% (409\/500) SMILES検証中\r[########--]  82% (410\/500) SMILES検証中\r[########--]  82% (411\/500) SMILES検証中\r[########--]  82% (412\/500) SMILES検証中\r[########--]  83% (413\/500) SMILES検証中\r[########--]  83% (414\/500) SMILES検証中\r[########--]  83% (415\/500) SMILES検証中\r[########--]  83% (416\/500) SMILES検証中\r[########--]  83% (417\/500) SMILES検証中\r[########--]  84% (418\/500) SMILES検証中\r[########--]  84% (419\/500) SMILES検証中\r[########--]  84% (420\/500) SMILES検証中\r[########--]  84% (421\/500) SMILES検証中\r[########--]  84% (422\/500) SMILES検証中\r[########--]  85% (423\/500) SMILES検証中\r[########--]  85% (424\/500) SMILES検証中\r[#########-]  85% (425\/500) SMILES検証中\r[#########-]  85% (426\/500) SMILES検証中\r[#########-]  85% (427\/500) SMILES検証中\r[#########-]  86% (428\/500) SMILES検証中\r[#########-]  86% (429\/500) SMILES検証中\r[#########-]  86% (430\/500) SMILES検証中\r[#########-]  86% (431\/500) SMILES検証中\r[#########-]  86% (432\/500) SMILES検証中\r[#########-]  87% (433\/500) SMILES検証中\r[#########-]  87% (434\/500) SMILES検証中\r[#########-]  87% (435\/500) SMILES検証中\r[#########-]  87% (436\/500) SMILES検証中\r[#########-]  87% (437\/500) SMILES検証中\r[#########-]  88% (438\/500) SMILES検証中\r[#########-]  88% (439\/500) SMILES検証中\r[#########-]  88% (440\/500) SMILES検証中\r[#########-]  88% (441\/500) SMILES検証中\r[#########-]  88% (442\/500) SMILES検証中\r[#########-]  89% (443\/500) SMILES検証中\r[#########-]  89% (444\/500) SMILES検証中\r[#########-]  89% (445\/500) SMILES検証中\r[#########-]  89% (446\/500) SMILES検証中\r[#########-]  89% (447\/500) SMILES検証中\r[#########-]  90% (448\/500) SMILES検証中\r[#########-]  90% (449\/500) SMILES検証中\r[#########-]  90% (450\/500) SMILES検証中\r[#########-]  90% (451\/500) SMILES検証中\r[#########-]  90% (452\/500) SMILES検証中\r[#########-]  91% (453\/500) SMILES検証中\r[#########-]  91% (454\/500) SMILES検証中\r[#########-]  91% (455\/500) SMILES検証中\r[#########-]  91% (456\/500) SMILES検証中\r[#########-]  91% (457\/500) SMILES検証中\r[#########-]  92% (458\/500) SMILES検証中\r[#########-]  92% (459\/500) SMILES検証中\r[#########-]  92% (460\/500) SMILES検証中\r[#########-]  92% (461\/500) SMILES検証中\r[#########-]  92% (462\/500) SMILES検証中\r[#########-]  93% (463\/500) SMILES検証中\r[#########-]  93% (464\/500) SMILES検証中\r[#########-]  93% (465\/500) SMILES検証中\r[#########-]  93% (466\/500) SMILES検証中\r[#########-]  93% (467\/500) SMILES検証中\r[#########-]  94% (468\/500) SMILES検証中\r[#########-]  94% (469\/500) SMILES検証中\r[#########-]  94% (470\/500) SMILES検証中\r[#########-]  94% (471\/500) SMILES検証中\r[#########-]  94% (472\/500) SMILES検証中\r[#########-]  95% (473\/500) SMILES検証中\r[#########-]  95% (474\/500) SMILES検証中\r[##########]  95% (475\/500) SMILES検証中\r[##########]  95% (476\/500) SMILES検証中\r[##########]  95% (477\/500) SMILES検証中\r[##########]  96% (478\/500) SMILES検証中\r[##########]  96% (479\/500) SMILES検証中\r[##########]  96% (480\/500) SMILES検証中\r[##########]  96% (481\/500) SMILES検証中\r[##########]  96% (482\/500) SMILES検証中\r[##########]  97% (483\/500) SMILES検証中\r[##########]  97% (484\/500) SMILES検証中\r[##########]  97% (485\/500) SMILES検証中\r[##########]  97% (486\/500) SMILES検証中\r[##########]  97% (487\/500) SMILES検証中\r[##########]  98% (488\/500) SMILES検証中\r[##########]  98% (489\/500) SMILES検証中\r[##########]  98% (490\/500) SMILES検証中\r[##########]  98% (491\/500) SMILES検証中\r[##########]  98% (492\/500) SMILES検証中\r[##########]  99% (493\/500) SMILES検証中\r[##########]  99% (494\/500) SMILES検証中\r[##########]  99% (495\/500) SMILES検証中\r[##########]  99% (496\/500) SMILES検証中\r[##########]  99% (497\/500) SMILES検証中\r[##########] 100% (498\/500) SMILES検証中\r[##########] 100% (499\/500) SMILES検証中\r[##########] 100% (500\/500) SMILES検証中\n","truncated":false}}
%---
%[output:6bfb1fba]
%   data: {"dataType":"text","outputData":{"text":"[12:35:56][INFO]  有効SMILES: 500 \/ 500\n","truncated":false}}
%---
%[output:6191fab8]
%   data: {"dataType":"text","outputData":{"text":"[12:35:56][INFO]  SMILES長: min=3  median=38  max=260  mean=45.7\n","truncated":false}}
%---
%[output:34d07dd1]
%   data: {"dataType":"text","outputData":{"text":"[12:35:56][INFO]  打ち切りされた系列 (> 98 文字): 3.8%\n","truncated":false}}
%---
%[output:2bb27021]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeydT2wlyX3ff9pH7XucE4UBH5eAENDEyjfGi72QgAHK3ou9Fgg4BxsZDqDlwcjB1oJIgIVORnKgDxEFy8BecmACSEAo6GpCyMUJkJsGMmKsmQAODNAHMkOacHxwRHKUoUm\/b88U1dPT773+97qrqz\/CfllVv6r61a8+1ez66XGG8849\/4MABCAAAQhAAAItI\/CO8T8IQAACEIAABHISYHjTBEhgmj4B1ocABCAAAQhAIDcBEpjcyJgAAQhAoHkCRACBrhMggen6E8D+IQABCEAAAi0kQALTwkMjZAg0T4AIIAABCDRLgASmWf6sDgEIQAACEIBAAQIkMAWgMaV5AkQAAQhAAALdJkAC0+3zZ\/cQgAAEIACBVhIggSl0bEyCAAQgAAEIQKBJAiQwTdJnbQi0hMDq6upMI03zn2ZLCyLruPjcInPi82dd9z2+We8f\/wETqHBrJDAVwsQVBLIQ0OWUlJsnu6unla5fZVxpY2WLj4nX1SfFba4ue5pcf7JMGytbnnEnJyea8oZkk4+4Ue2k1J+0ubb6pklj08aMs8fHakya0sbEba7u5ro2JQQgkJ0ACUx2VoyEQGkCurB0MSclu3Merzubyrhd82VzperjpDFJaaz8Je1qy67+pNSXpuQ4teVDY1VXKckmyeaktvpcO1mqT2OcXe24ZI+3k3X1JyV\/Ghe3yxZv56nLV1Juvvy6PtWdXaXa4\/pkV7\/GoUoJ4CwgAiQwAR0mW4HALAnoQk1Tck2N0QWctCdt48alzdPYpF0251P1ZH+etvyM8yF7mqb51xz5deNUl01tlWqrLqkum+oIAhDIRoAEJhsnRkGgEgLuokpeVrK7BVRP9qstuxtTRSl\/8ivF\/ckeb7u67Gly\/VlKzXfrqa45ak+Sxrixqksa78pkXW1J\/VVIa6fJ+dZaTs42tqQDAhCojAAJTGUocQSBbATcZVjXpefWcWU8ykmxuPEqNUflJLkx8ql6Vmm8k+a4ukq1k1IMrk+lpDEqndTOK82V7yLzNFcqMj\/veoyHAAReESCBecWBrxConYAuPGnWl57WeC1TmbZR2aV4LGo7aY7qrlQ9KfXFJV8aE7eVrc\/C57SYtGaaNC+5P7U1Vn0IAhCYLQESmNnyxTsE3iCQdrmlXXpxm+ao\/YajChrym3SjddLsblyyf9JYNydrKV\/yP2n8tP5Jc7P0yb\/iiI+VLU3xMdQhAIH6CZDA1M+8uyuy8yAI6DLXJS+pnmdTRebk8Z9lrGJWHOPGTuuPz0v6UVvzNUal2qpLqsumukq1VZdUl011KdmWDUEAAm8SCC6B0Te+9OY2zWSTstqT42hDoAoCuqT0HCYle9K\/bBqnMtknu2zxUvW41C\/Fba4uu\/y6dryUXf1JuTGya4wkm9pOzia76s6uMs0muzSpT\/15JF95xqeNTcaeNkY2jdN6TmrL7qR2kT43nxICEBhPIKgERi8KvTAk1d22VT85OYl+\/q\/6NLvrp4TALAjo+UzKrSO7q6sc15Z9mtz8tHHqkyb1qV\/fL1J8nOxOsqtfittkd231SXHbtD6Nl9LmuLnj+mSX3Li0Uv3yrz7VVSY1zp42TmOlZJ\/askuqJyW7FLcrrqQt3k8dAhB4RSCoBObVlvgKAQhURUAXqTTJn\/qlcWPUJ6X1yy4l+2STkvZx7TxjnY8ic9zcWZa+xjXLPePbdwJ+xhdUAsM3vp8PGVFBAAIQgAAEqiYQVAJTNRz8QQACEIBA8wSIAAJpBIJMYKr+GfLZ2ZkhGPAM8AzwDPAMtPEZSLv8Q7AFl8DMInn57LPPbHNzE8HAu2fgX\/zqr9p3P\/zQVPKMzup7FL88W+1+Bp48eRL9n\/AQkpb4HoJKYKpOXgRK2fazZ89sf3\/fDg8PS2l3d1cuK\/FVNpY2zIfX9Oft8z\/8Q\/u3v\/zL9vnnnxu8pvOKP\/fwglf8eai67svzpTh0h0WXT2BfgkpgdDZKYpzUlvSHe51Nddkk1dPs6ktqfX3dNjY2Skk+5FdlWV9dmC9O8NqwiWc9ei6\/8pWvRM8lvPJ9f8ILXhO\/twJ537vnXO\/S0BRUAqOEJK74YTl73Kb6OLv6EAQgAAEIQAACfhIIKoHxE\/Evonrvvffsm9\/8pqn8hdX3WnPxiRO8pvBfWzM7OjIbDqPnCl5TeMW6eb5iMDJU4ZUBUmwIvGIwZlQlgZkR2DS3eqA\/+eSTtC5sKQTg9RrKl770uvK6SLZfm+H1GkTGAl4ZQb0eBq\/XIDIW8MoIqsQw7xOYEntjKgTaRWBMYhJtYlJfNIAvEIAABLpFgASmW+fNbttAwCUrrlTM9\/dm8bbxPwhAAAITCQTfSQIT\/BGzwWAIuCRGZTCbYiMQgAAEihEggSnGjVkQqJ+APoFJJi\/Hx2ZbW2aXl\/XHw4oQmESAPgjMmAAJzIwB4x4ClRBIS14qcYwTCEAAAu0kQALTznMj6q4RcJ+8KJHp2t6L7ZdZEIBA4ARIYAI\/YLYHAQhAAAIQCJEACUyIp8qemidQNAL3CUtambQVXYN5EIAABAIgQAITwCGyhUAI6MdEadL24na1EQQgAIGOEyCBCfMBYFcQgAAEIACBoAmQwAR9vGwuCAL69CW+kWQ73kcdAhCAQEcIzCaB6Qg8tgmBSgnoz7hkVaUL4wwCEIBA+wiQwLTvzGYa8dnZmVWlmQYaonN9spJFIe6dPUEAAhEBvmQnQAKTnVXwI5W4\/Ktv\/Rvb3NysRL\/1278bJUPBg6t7g0py3Jpra2ZHR2bDobNQQgACEOgEARKYThxztk0qgfmrv\/xz+\/rTb9s3Pv1eKX348ScmX9lWZtQDgUk\/QnoYRAUCsyKAXwi0h0CQCczq6upbJyCblOyQTUrau9x+72sf2HJZvf9BlxEW37s+XRmn4l6ZCQEIQCA4AsElMGnJiGwnJycmqe5OUXXZJNWdnRICjRDQpy+NLOzPokQCAQhAICuB4BIYJSNZN884CHhLQMmMk7dBEhgEIACB5ggEl8A0h5KV20\/Asx24HyWRyHh2MIQDAQj4QKATCYw+ldGPiCTVfQBPDBBIJZBMVtSOJzLJScfHZltbZpeXyR7aEIAABIIm0IkExiUuSl5UL3Ki+hs6Tre3tzYLNe3Tcbm\/u7O7knK+mt5Tm9YXs9uXL83JlLyMjA97GPXJ9tAePYf3o+RGiuaM2vE+6mF+n3KunOu0Z8DdVSpHr5Bg\/+tEAlPF6W1vbz\/8bpS9vT07PT3NLT1MFxcXuecVWavIHMUmVtfXN3Z1dVVK1zfXcmXn5+eF9+s7ryKMJ80RsHj\/35ycmDT35S8\/MEy2nz9\/bjc3N6aya7zirIrU4ZXvHQav9vA6ODh4uK90d+ndEqJiCUyI26tuT\/v7+3Z4eBhpZ2fHlpeXc2tpackWFxdzzyuyVpE5CwsLEbDBYGDz8\/Ol1H+3H\/kqs1\/feRVhPGnOi1EiktaftMfbjx8\/tn6\/b8Ph0LrGK41VHhu88r3D4NUeXrqj3H21u7sbvYtD\/NKJBMb96Eg\/PlLdHaTqskmqO3taub6+bhsbG5FWVlZMl3xeKSnQZZN3Xp3jtffeXM\/m5uZKqdfryVUhTm6\/beDlYp1pOUomB9IosYzWiddHNrFWP7wGuZ43eMEr+n4afQ+VLlN8NPl86Y5y95XuruhlHOCXIBOYtGRENil5hrJJSTttCHhB4PWfg7H7+1fhqO3qryx8hQAEINBJAkEmMJ08STbdfgJKTrQLV6oeT1Zkj7fVjyBgBgMIdJIACUwnj51Ne01ASYqSlWSQsidttCEAAQh0lAAJTEcPnm17TkDJSloS42PYxAQBCECgAQIkMA1AZ0kIpBJIJi3xtpKZuFIdYIQABCDQHQIkMN0561B3Gt6+lKhoVyqVxKiuMi7ZEAQgAIEOEyCB6fDhs3VPCShRiScvk8JcWzM7OjIbDieNog8CEIBAcARIYMoeKfMhUBcBJTV1rcU6EIAABDwnQALj+QERXscI6NMXbdmVqjvJRhLjaFBCAAItJ1A2fBKYsgSZD4E6CZDE1EmbtSAAAY8JkMB4fDiEBoGIgJKWqPL6S7L92kwBAQjkIcDYthMggWn7CRJ\/eASm\/Zgo3n98bLa1ZXZ5GR4HdgQBCEBgAgESmAlw6IKAdwSUvPAJjHfHUiQg5kAAAuUIkMCU48dsCNRHgOSlPtasBAEIeE+ABMb7IyLAzhNQ4iJV+slL56kCAAIQaDkBEpiWHyDhB0xASYukxEUKeKtsDQIQgEBeAiQweYkxvhICOEkhoGRFUpdKJS2S2ggCEIAABN4gQALzBg4aEGiQgJIVSSGoVBIjqY0gAAEIQOANAh1NYN5gQAMCfhJQEiMpiZH8jJKoIAABCDRCIMgEZnV19S2YsknJDtmkpJ02BLwhoCRGIonx5kgIBAKdJeDRxoNLYNKSEdlOTk5MUt3xV102SXVnp4SAlwRIYrw8FoKCAASaIRBcAqNkZBLKaf2T5tIHgcYJJJOYtTWzoyOz4bDx0AgAAjUQYAkIPBAILoF52Fmiok9YpISZJgT8I6AkZVJU0\/onzaUPAhCAQCAEOpPA6JMXiSQmkCe3C9sY92dextm7wKTpPbI+BCDgDYHOJDBliZ+dnZnT7e2thSjH6P7uzu5KyvkKkVNdexJDrWVKWEZSXXJ21VGY34ucK+da5hlwd5VKvS9CFQlMxpPd3t62zc3NSHt7e3Z6eppbepguLi5yzyuyVpE5ik04rq9v7OrqqpSub67lys7Pzwvv13deRRhPmjP35S9bXAKo8Sr\/5uREfZFUlz2prvFK7j9vG1753mHwag+vg4OD6K7SnaW7S++QEEUCk\/FU9\/f37fDwMNLOzo4tLy\/n1tLSki0uLuaeV2StInMWFhYiGoPBwObn50up\/24\/8lVmv77zKsJ40hwBe3Fzo8JcqfEyuFJ21dPUNV5pDPLY4JXvHQav9vDSHeXuq93dXb1CglQnEhj3Z1\/0519UdyepumyS6s6eVq6vr9vGxkaklZUV0yWfV0oK+v1+obl51yo6XnvvzfVsbm7ubeWw9Xo9uSq11zbwKso5bZ6AyZ5ajhJKu7+3wajUmAf99V\/b4Hd+xwb\/8A9Rwun78\/UQ9yhJbrreteerLG94DSwPwyZ56Y5y95XuLr1TQlSQCUxaMiKblDxE2aSknTYEvCIwSl6ieFR+6UtRlS8QgAAEukygTQlMl8+JvXeVgEtWVDp1lQX7hgAEIBAjQAITg0EVAt4R0CcuCipeurrsCAIQgMBUAmEOIIEJ81zZVVsJ6FMWxe5K1Z2UuKTZXT8lBCAAgQ4RIIHp0GGzVc8JKEGJS+G6hEWlJBuCQMsIEC4EZkGABGYWVPEJgaoIxBMa1avyix8IQAACLSdAAtPyAyT8gAmkJSxptoARVLM1vEAAAiESIIEJ8VTZEwQgAAEIQCBwAiQwgR8w22ueABFAAAIQgED1BEhgqmeKRwhAAAIQgAAEZkyAe5TDJwAAEABJREFUBGbGgJt3TwRBE1hbMzs6MhsOg94mm4MABCCQJEACkyRCGwIQgAAEIAAB7wnMPIHxngABQgACEIAABCDQOgIkMK07MgKGAAQgAIEOEGCLUwiQwEwBRDcEIAABCEAAAv4RIIHx70yICALZCRwfm21tmV1eZp\/DSAhkIcAYCHhOgATG8wMiPAhAAAIQgAAE3iZAAvM2EywQgEDzBIgAAhCAwEQCJDAT8dAJAQhAAAIQgICPBIJMYFZXV1NZp9llk1InYOwuAXYOAQhAAAJeEwgugRmXjKTZZTs5OTFJda9PiuAgAAEIQAACEHggEFwCo2TkYXftrRA5BCAAAQhAAAITCASXwEzYK10QgAAEIAABCARCID2BCWRzbhv68VDZT2bOzs7M6fb21kKU43V\/d2d3JeV8hcjJpz3d39+bdPvyZZDPpE+siSXM916I5+ruKpXuXRxi2YkEpoqD297ets3NzUh7e3t2enqaW3qYLi4ucs8rslaROYpNrK6vb+zq6qqUrm+u5crOz88L79d3XkUYVz3n+fPndnNzYyrhle97El7wqvr7Uf6cmny+Dg4OortKd5buruhlHOCXziQw+hRG5+dK1fNof3\/fDg8PI+3s7Njy8nJuLS0t2eLiYu55RdYqMmdhYSFCMhgMbH5+vpT67\/YjX2X26zuvIoyrnvP4137N3vnxj224tmbwyvc9CS94Vf39GPfX5POlO8rdV7u7u9G7OMQvnUhg9OMjSQfoStXzaH193TY2NiKtrKyYLvm8UlLQ7\/cLzc27VtHxYtKb69nc3Fwp9Xo9uSq11zbwKsp5FvPgNcj1vIXJKx+DPM8hvPKxbZKX7ih3X+nuil7GAX7pRAIz7tyUzOgTGUn1ceOwQwACEIAABCDgF4EgE5hxyUiaXTbJr2MhGgi0kwBRQwACEKiLQJAJTF3wWAcCEIAABCAAgWYIkMA0w51VZ0IApxCAAAQg0BUCJDBdOWn2GSaB42OzrS2zy8sw98euIAABCIwhQAIzBkwRM3MgAAEIQAACEKiHAAlMPZxZBQIQgAAEIACBdAKFrCQwhbAxCQIQgAAEIACBJgmQwDRJn7UhAAEIQKB5AkTQSgIkMK08NoKGAAQgAAEIdJsACUy3z5\/dQwACzRMgAghAoAABEpgC0JgCAQhAAAIQgECzBEhgmuXP6hBongARQAACEGghARKYFh4aIUMAAhCAAAS6ToAEputPQPP7JwIIQAACEIBAbgIkMLmRMQECHhFYWzM7OjIbDj0KilAgAAEIzJ4ACczsGbMCBCAAAQhAAAIVEyCBqRgo7iAAAQhAAAJdIND0Hklgmj4B1ocABCAAAQhAIDeBIBOY1dXVt0DIJiU7ZJOSdtoQgAAEIOAzAWLrOoHgEpi0ZES2k5MTk1R3h666bJLqzk4JgdYQOD4229oyu7xsTcgECgEIQKAKAsElMEpGqgCDDwhAAAKTCNAHAQg0SyC4BCYNJ0lNGhVsEIAABCAAgfYS6EQC097jIXIIjCOAHQIQgEC3CXQqgdGfcyn6aczZ2Zk53d7eWohy3wr3d3d2V1LOV4icfNrT\/f29SbcvXwb5TPrEmljCfO+FeK7urlLp3sUhlp1JYMokLzr47e1t29zcjLS3t2enp6e5pYfp4uIi97wiaxWZo9i01+vrG7u6upqoaf3XN9dyZefn54X36zuvIoyrnvP8+XO7ubkxlfDK9z0JL3hV\/f0Y99fk83VwcBDdVbqzdHdFL+MAv3QigSmbvOjc9\/f37fDwMNLOzo4tLy\/n1tLSki0uLuaeV2StInMWFha0VRsMBjY\/P19K\/Xf7ka8y+\/WdVxHGVc95\/Pix9ft9Gw6HBq9835PwglfV349xf00+X7qj3H21u7sbvYtD\/NLSBCb\/USiJcXKz9eMkZ1Pd2dPK9fV129jYiLSyshJd8rro80hJgS6bPHPqHqu99+Z6Njc3V0q9Xk+uCnFye24DLxdrk6VYD14nnL4\/X01ySq7N8zXI9f0Jr\/bw0h3l7ivdXdHLOMAvQSYwyWRE7bji5+jscRt1CEAAAhCAQJAEAtpUkAlMQOfDViAAAQhAAAIQSCFAApMCBRMEWkNgbc3s6MhsOGxNyATaaQJsHgKVESCBqQwljiAAAQhAAAIQqIsACUxdpFkHAhBongARQAACwRAggQnmKNkIBCAAAQhAoDsESGC6c9bstHkCRAABCEAAAhURIIGpCCRuIAABCEAAAhCojwAJTH2sm1+JCMIjcHxstrVldnkZ3t7YEQQgAIEJBEhgJsChCwIQgAAEIAABPwnUmcD4SYCoIAABCEAAAhBoHQGvEhj9u0TTCGYZM80H\/RCAAAQgAIH2ECDSNAJeJTAKUAlKXLI5ya5\/u8i1KSEAAQhAAAIQ6CYB7xIYJShxKWlxkr2bx8SuIQABCDRHgJUh4CMB7xKYJCSSliQR2hCAAAQgAAEIeJHAuE9Y4sfhbCqVxEiqx8dQhwAEukCAPUIAAhB4m4AXCYySEyclKZJrq3Rhq64+16b0n8DZ2ZkV1cXFhUluvv+7JUIIQAACEKiLgBcJTHyzSlIkl6i40o1Rn6tT+k9ge3vbNjc3C+mjjz6yp0+fmkr5ePLkSZQM1b1r1oMABCAAAf8IeJHAuCQlXsYTFdkl4XOl6uOUNkY2KTlHNilpp10Nga8\/\/bZ949PvFdJv\/v537dd\/74\/s42\/9sX348Sf27NmzaoLCCwQgAAEItJ6AFwlMMlmJt0VYbUmJhkrZxkljkn2yaZ6kuutXXTZJdWf3q2x3NO997QNbLqj33v8VG\/7Smi2PyuX3P2g3iFlFv7ZmdnRkNhzOagX8QgACEPCSgBcJjJIHyRFSXXLtPKWSkTzjGQsBCEAAAhCAQPsITE1g6tiSkg7JraW65JIYlVLc5sZSQgACEIAABCDQPQJeJDBKThz6eJKiuuwqJdURBCAAAQhAoAUECHHGBLxIYFxykiy1d2dTXUq2ZatD7q\/yqry9vbUQ5Tje393ZXVnd30fuyvi6H\/lwcUTORl9C5M6ewvx+4lw516aeAd1TTqPXZrD\/eZHAxOnGP42RPdmWrQnF\/zrw3t6enZ6e5pYeKP1ekyJz65ij2MT2+vrGrq6uSunFixu5srK+bm5exXJ9cx35Oz8\/z829DnZNrfG3f\/Zn9v9\/4zfs+V\/8RfRXzHWGTcXStnV9\/34szbPAO2rSmvDK985vktfBwcHDr67Q3RW9PAP84l0C4yvj\/f19Ozw8jLSzs2PLy8u5tbS0ZIuLi7nnFVmryJyFhYUI\/2AwsPn5+VLqv9uvxJdiefTokTl\/PvMrwrzsnMePH1u\/37fhcGi+P19l91r1fHjle4fBqz28dEe5+2p3dzd6F4f4pRMJjH7spE9yJNXdQaoum6S6s6eV6+vrtrGxEWllZcV0seaVkgJdNnnn1Tlee+\/N9Wxubq6Uer2eXFmvhK\/eyEdcclgni7asJUaD1wmnR89Xoe+ROpm34fuxTh7T1oLXINcz3SQv3VHuvtLdpXdniPIigVEC4STIrq4y2XY22ccpLRmRTUrOkU1K2mlDAAIQgAAEIOAvAS8SGCUQTkLl6iqTbWeTHUFgLAE6IAABCEAgaAJeJDD6VEUKmjSbgwAEIAABCECgMgJeJDD6VEUKKImp7IBwBAEIQAACEIDA2wS8SGBcWEpiJBIZR4QSAhCAAAQg0CUC2ffqRQKjhEVyYSuJSas7GyUEIAABCEAAAt0m4EUCo4RFUhKTRd0+MnYPAQhAAAKzIoDf9hDwIoFxuJTESGqrHCf1IwhAYERgbc3s6MhsOBw1+A8CEIBAdwh4lcA47Epc9EmMa1NCAAIQ6AYBdgkBCGQl4GUCo+CVxKhEEIAABCAAAQhAIEnA2wQmGShtCEBg9gRYAQIQgEBbCJDAtOWkiBMCEIAABCAAgQcCJDAPKKg0T4AIchM4Pjbb2jK7vMw9lQkQgAAE2kyABKbNp0fsEIAABCAAgY4SIIGJHTxVCEAAAhCAAATaQYAEph3nRJQQgAAEIAABXwk0EhcJTCPYWRQCEIAABCAAgTIESGDK0GMuBCAAAQg0T4AIOkmABKaTx86mIQABCEAAAu0m0JkERv80gZQ8LtmkpJ02BCAAgYwEGAYBCDRAoBMJjBIU\/dMEkuqOs+qySao7OyUEIAABCEAAAn4T6EQC4\/cREB0EShJgOgQgAIEOEiCB6eChs2UIQAACEIBA2wl0IoFxPyLSj4lUb\/uheRY\/4TRJYG3N7OjIbDhsMgrWhgAEIFA7gU4kMC5xUfKiehHKZ2dn5nR7e2shynG5v7uzu7K6v4\/clfF1P\/Lh4oicjb6EyJ09hfn9xLlyrk09A+6uUjl6bQb7X\/sTmJqOZnt72zY3NyPt7e3Z6elpbulhuri4yD2vyFpF5ig24by+vrGrq6tSevHiRq6srK+bm1exXN9cR\/7Oz8+95VeEeZVzfH++qtxrFb7gle8dBq\/28Do4OIjuKt1Zuruil2eAX0hgMh7q\/v6+HR4eRtrZ2bHl5eXcWlpassXFxdzziqxVZM7CwkJEYzAY2Pz8fCn13+1X4kuxPHr0yJw\/n\/kVYV7lHN+fryr3WoUveOV7h8GrPbx0R7n7and3N3oXp31pu60TCYz70ZF+fKS6OzTVZZNUd\/a0cn193TY2NiKtrKyYLta8UlLQ7\/cLzc27VtHx2ntvrmdzc3Ol1Ov15Mp6JXz1Rj7iksOi++rCvDY8Xz6dA7wGud5F8GoPL91R7r7S3aV3Z4jqRAKjg1OCIqkel2xS3EYdAq0hcHxstrVldnnZmpAJFAKvCPAVAuUIdCaBKYeJ2RCAAAQgAAEI+ESABMan0yAWCECgNgIsBAEItJsACUy7z4\/oIQABCEAAAp0kQALTyWNn080TIAIIQAACEChDgASmDD3mQgACEIAABCDQCAESmEawN78oEUAAAhCAAATaTIAEps2nR+wQgAAEIACBjhJoKIHpKG22DQEIQAACEIBAJQRIYCrBiBMIQAACEIBADQRY4oEACcwDCioQgAAEIAABCLSFAAlMW06KOCGQRmBtzezoyGw4TOvFBoGqCeAPAt4QIIHx5igIBAIQgAAEIACBrARIYLKSYhwEINA8ASKAAAQg8JoACcxrEBQQgAAEIAABCLSHAAlMe86KSJsnQAQQgAAEIOAJARIYTw6CMLIRODs7s6qUbUXPRx0fm21tmV1eeh4o4UEAAhColgAJTLU8Z+sN77a9vW2bm5uV6MmTJ1EyBFYIQAACEGgfgc4kMKurqyYlj0g2KWmn7SeBrz\/9tn3j0++V1ocff2LPnj3zc5NEBQEIQAACUwnkSWCmOvN1gBKUk5MTk1R3caoum6S6s1P6S+C9r31gy1Xo\/Q\/83SSRQQACEIDAVAKdSGDiFJSsxNvUIQABCEAAArMlgPdZEOhMAqNPWKRZQMQnBCAAAQhAAAL1EuhMAqNPXiSSmHofMFaDAASaJ+\/FLnAAABAASURBVEAEEAiRQGcSmLKHF\/+ru7e3t+aL4nGVrTtG93d3dldW9\/eRuzK+7kc+HuIY1eWwjL8HX6O9yZfkyzkWjUOMpNuXL715JovuhXn+vFc4i3afRfwu0HsuVJHAZDzZ+F\/f3dvbs9PT09zSQ3VxcZF73ri1fvrTn9qnn35ayV8p1l9N1h6F4\/r6xq6urkrpxYsbubKyvm5uXsVSlT+3r+ub6yi+8\/Pzys5j3DnN0v78+XMTI5VVP1\/VxZ3\/e6WOteGV71zg1R5eBwcHD\/eCe69HL7zAvpDAZDzQ\/f19Ozw8jLSzs2PLy8u5tbS0ZIuLi7nnjVvr5z\/\/uX3xxRdW5V8tFo7BYGDz8\/Ol1H+3L1dW1pfmP3r0yKry5\/bl\/FV5HuPOaZb2x48fW7\/ft+FwaFU\/X7OM2wff8Mr3DoNXe3jpjnL31e7ubvQuDvFLJxIY92df9OdfVHcHqbpskurOnlaur6\/bxsZGpJWVlehi1uWaR7o8ddnkmTNtrGKt+q8W9+Z6Njc3V0q9Xk+hWa+Er97IR1xyWMRf2l7kV\/6m8W1Dv\/YyeJ1wVv18tWH\/RWOcxfdj0VjaMA9eg1zv\/SZ56Y5y95XuLr3rQlQnEhgdnBIUSfW4ZJPiNuoQaA2BtTWzoyMbfQTTmpAJFAIQgEAVBDqTwFQBq5gPZkEAAhCAAAQgUDUBEpiqieIPAhCAAAQgAIHyBKZ4IIGZAohuCEAAAhCAAAT8I0AC49+ZEBEEIAABCDRPgAg8J0AC4\/kBER4EJhI4Pjbb2jK7vJw4jE4IQAACoREggQntRNkPBCAQBgF2AQEITCRAAjMRD50QgAAEIAABCPhIgATGx1MhJgg0T4AIIAABCHhNgATG6+MhOAhAAAIQgAAE0giQwKRRwdY8ASKAAAQgAAEITCBAAjMBDl0QgAAEIAABCPhJgAQm\/VywQgACEIAABCDgMQESGI8Ph9AgAAEIQAAC7SJQX7QkMPWxZiUIQAACEIAABCoiQAJTEUjcQAACEIBA8wSIoDsESGC6c9bsNEQCa2tmR0dmw2GIu2NPEIAABMYSIIEZi4YOCEAAAnkJMB4CEKiLAAlMXaRZBwIQgAAEIACBygh0KoFZXV19C5xs0lsdGCDQQgKEDAEIQKArBDqTwKQlKbKdnJyYpHpXDp19QgACEIAABNpOoDMJTNsPqh3xE2XtBI6Pzba2zC4va1+aBSEAAQg0SYAEpkn6rA0BCEAAAhCAQCECQSUw4wjox0P6MdG4fuwQgAAEIAABCLSLQCcSmCqO5OzszJxub2\/NB7l93d\/d2V0Vur+PXFbirwJf9yMfD\/sa1RVcJbGNWMmX5MM5lolBjKTbly+9eCbL7IW5frxXOIf2n4O7q1TqPZdBrRzSmQRGn8LohFypeh5tb2\/b5uZmpL29PTs9Pc0tPUwXFxe5541bS760h+vrG7u6uiqtFy9u5M6q8FeVr5ubV3uryp\/jdH1zHe31\/Py8svMYd06ztD9\/\/tzESGXVz9cs4\/bBN7zyvcPg1R5eBwcH0V2lO0t3V\/SyC\/BLJxIY\/fhI0vm5UvU82t\/ft8PDw0g7Ozu2vLycW0tLS7a4uJh73ri1FhYWoi0MBgObn58vrf67\/cr8VeVLe3v06JFV5c9xcv6qPI9x5zRL++PHj63f79twOLSqn69Zxu2Db3jle4fNlFeB96kPz9CkGJrkpTvK3Ve7u7vRez3EL51IYMYdnJIZfSIjqT5unOzr6+u2sbERaWVlxXSx5pUuT102eedNGq\/YenM9m5ubK61eryd31qvAX68CX\/IRl4KrIjaxkl\/5m8S2LX3ay+B1Alv189UWBkXinMX3Y5E42jIHXoNc7\/0meemOcveV7i6960JUpxKYtCRFNinEw2VPEIBAJgIMggAEWkigUwlMC8+HkCEAAQhAAAIQSCFAApMCBRMEaiXAYhCAAAQgkJsACUxuZEyAAAQgAAEIQKBpAiQwTZ9A8+sTQZsJrK2ZHR2ZDYdt3gWxQwACEMhNgAQmNzImQAACEIAABCDQNIHmE5imCbA+BCAAAQhAAAKtI0AC07ojI+AqCei3i1alKuPCFwQgAIFpBLreTwLT9Seg4\/vXr9nWr9uuQk+ePIn+vayOI2X7EIAABGohQAJTC2YW8ZXA159+277x6fdK68OPP7Fnz57Vv83jY7OtLbPLy\/rXZsWOE2D7EGiWAAlMs\/xZvWEC733tA1uuQu9\/0PBOWB4CEIBAtwiQwHTrvNktBIIhwEYgAIFuEyCB6fb5s3sIQAACEIBAKwmQwLTy2Ai6eQJEAAEIQAACTRIggWmSPmtDAAIQgAAEIFCIAAlMIWzNTyICCEAAAhCAQJcJkMB0+fTZOwQgAAEIQKClBAomMC3dLWFDAAIQgAAEIBAEgc4kMKurqyYlT002KWmnDQEIQAACEKicAA4rI9CJBEYJysnJiUmqO3qqyyap7uyUEIAABCAAAQj4TaATCYzfR0B0EChBYG3N7OjIbDgs4YSpHSLAViEQDIFOJDD6hCWYE2MjEIAABCAAAQhYJxIYzhkCEPCEAGFAAAIQqIhApxIY\/TmXop\/GnJ2dmdPt7a35IPcM3N\/d2V0Vur+PXFbirwJf9yMfD\/sa1RVcJbGJVcX+FJvkw3NBDH58f3IOnENTz4C7q1TqvRSqOpPAlEledPjb29u2ubkZaW9vz05PT3NLD9PFxUXueePWki\/Fdn19Y1dXV6X14sWN3FkV\/qrydXPzam8V+XtgVLW\/65vriN35+Xll5zvu3MfZq36+xq0Tih1e+d5h8GoPr4ODg+iu0p2luyt6OQX4pRMJTNnkRee+v79vh4eHkXZ2dmx5eTm3lpaWbHFxMfe8cWstLCwoNBsMBjY\/P19a\/Xf7lfmrypf29ujRI6vKn+M0K39Vnu+4c3\/D\/nd\/Z\/\/sD\/7Alt95x6p+vt5Yp8Dz7vt8eOV7h8GrPbx0R7n7and3N3qvh\/ilEwmMDk5JjJPakn6c5GyqyzZO6+vrtrGxEWllZSVKGnS55tH8KMno9\/uF5o5bR\/H25no2NzdXWr1eT+6sV4G\/XgW+5CMuBVdFbGIlv7PwN+6cZmnXXgajZ0vJWdXP1yzjbto3vAa53kXwag8v3VHuvtLdpXddiOpEAqPkJK74QTp73EYdAkUJ6GP2KlR0feZBAAIQCJFA2p46kcCkbRwbBGZBQD9v1s+dy+rJkyfRHxqfRYz4hAAEIBACARKYEE6RPXhD4OtPv23f+PR7pfThx5\/Ys2fPvNkTgUAAAhDwkQAJjI+nQkytJfDe1z6w5bJ6\/4PW7p\/AIQABCNRFgASmLtKsAwEIQKAgAaZBAAJvEyCBeZsJFghAAAIQgAAEPCdAAuP5AREeBJonQAQQgAAE\/CNAAuPfmRARBCAAAQhAAAJTCJDATAFEd\/MEiAACEIAABCCQJEACkyRCGwJtIrC2ZnZ0ZDYctilqYoUABCBQmgAJzFSEDIAABCAAAQhAwDcCJDA1n8jFxUX0G1b5dfM1g2\/hcnmfET1bUtq8Fm6fkCEAgbYTmHH8JDAzBhx3r8vlO9\/5jn300UdW9lfNa75+bX3cP\/WwCOh8dc5Zpefq6dOnqc8X\/zRBWM8Gu4EABMxIYGp8CpTAfPHFF1bFr5vXr6vXr5yvMXyWqplA3ufkN3\/\/u\/brv\/dH9vG3\/viNf8pAzwn\/NEHNh8dyPhAghsAJkMA0cMCV\/Lp5\/bp6fuV8A6dX35JZnpN\/\/uV52\/3h5\/b+4lftvfd\/xYa\/tGbLo\/KNf87gff5pgvpOjZUgAIG6CJDA1EWadSAAgW4RYLcQgMBMCZDAzBQvziEAAQhAAAIQmAUBEphZUMUnBJonQAQQgAAEgiZAAhP08bI5CEAAAhCAQJgEOp\/ArK6umhTm8Ta4K5b2jkDa74cpavNuc7GAsu5JfytQyjq+qnGxUKlCAAIlCHQ6gVHicnJyYpLqJTgydQYEfvb3f2v\/87\/+0H729xcz8B6ey59N4ZX398pM+v0zvv5eGSUZn332WabfszTp9+ZM2nvZPl\/ZTfuOULL3\/e9\/31ROG0u\/RZzgNdsnIdQEZrbU8F4LgZ+NEpf\/9d9+WMtaISwyjVfe3yuj3zWUJvd7ZZQsVKEq2Sse\/c6bLHvVPrT2pLFZxqQxGmeTP8WnOKuQ4q9LSlx+8IMf1LVc69eB1+yPkARm9oxZoSCBXq8XzfzSOzymEYgpX6bxyvJ7Zd74\/TH6XUNpev17Zar6ROe3fvt3o39eY8r2cnVn2uv7r34\/zsSxWcakMRpne+2vSnY\/+clPIn5VJESTfLgDmDRm1n0uBh\/L5N5djEl71rabX3\/ZnhW5GTKeVdaHbtI4t9TP\/u+F\/b\/Rpwtl5bO\/KmKL+4jXy3LTfJ\/95YntH1\/+3G5HmrSnPP7kZ5qcP32aoE8vykg+\/uov\/7yyC9jFluV7LMvYLGOm8Yr3O3\/adxlumisfYldVMjTtR2NaR\/GrnDZ2Vv368VtdCdukd3laX\/JHl+JUhldVe1UMoYoEZsrJfvWrX7X19XXTw1j2m1I+tNyPP\/\/X9qN\/96S05MdXf1XEFvcRr8PuF8\/Of\/yTb9l\/+D\/\/2\/7Tn3xq4xiNsxfl6Pz9j\/\/yffvv\/\/nfl5J86BnW90bZ7y\/Nlx\/5U4zT9qcx08ZmGTNtnXi\/86d9V8VOewhJk\/aiH7\/pjHXWvkmxTYo9b5\/8VbFX+dAdprssbwy+jyeBmXJCOvT9\/X07PDxEMPDuGfj8Rz+yf\/mnf+pdXHy\/8L7gGfDnGdAdNuWqa2U3CUyGY1MSs7GxYQgGPAOhPwPsj2c8vGdAd1iGq651QzqdwLi\/Pq2\/Qq16606PgCEAAQhAAAIdJdDpBEZnrsRFUh1BoGkCrA8BCEAAAtkIdD6ByYaJURCAAAQgAAEI+ESABKbm09CPq6Sal824XPPDxCaueETOHrd1tS4Wyb3LJmW1J8eF3E5yUTuu+N6dPW7rUn3c\/vPau8IsjYuzuTLOIs0W76eenQAJTHZWpUfqwdWPqyTVSzsM1IH4OLktipezqe7sXSzT9i9bGp9x9i5xE4O0\/TpeKl2\/xqotqe7sXSm1Z+1dUt3tW3XZJNWn2V1\/6KVYiImkeny\/sjk5u8Y4m+rOTlmMgFcJTLEtMAsC3SKgF2C3dlxut\/Aqx4\/ZEPCVAAmMryfT4bj0\/0ykDiNg6zUQ0DMm1bBUa5Yg2ct3VJN46dmS8nksPLqTE0lgOnnsfm9aLwWJb36\/z6nt0ekZk3jO2n6SfsavZ0vi+Zrd+ZDAzI4tngsQ0Dd8gWlMgUAuAjxnk3Hp0s3FaLK74HuTvGBXz5GTwNTDmVUyEtCLIONQhkGgMAGes\/HoxIYLeDyfZE8aL9mS42hXT4AEpnqmeIQABOolwGoVEdDFS\/KSHSa8srOaxUgSmFlQHeNTLwY98JLqY4Z12iwu4iOp7mCoLpukurNTviIgJmIjqf7Kaqa6bJLqzt71UizERFLd8VBdNklKGVLZAAAEUUlEQVR1Z+9Sqb07uX2LhbOpPs3u+rtQOi4q3X7FSG1J9Wl210+ZjwAJTD5epUfrYZZKOwrYgfhIyS3KJiXtjbcbCCCNg2xSMhzZpKS9S+20\/csmJTnIJiXtXWhr33HF9+zscZvq4+zqC11u766M7zfNpv5xdvWhfARIYPLxYjQEIAABCEAAAh4QIIHx4BBKhsB0CEAAAhCAQOcIkMB07sjZMAQgAAEIQKD9BMonMO1nwA4gAIEZE9AfZsy7RJY508aoP4\/iMWpevK16mk12aVKf+hEEIFAtARKYanniDQIzJ6CLMim3qOyunla6fpVxpY2VLT4mXlefFLe5uuxpcv3JctxY\/WHHeF9yntrqV5km9Unyk0UaKzlfybrakut3pWyS1pBNdQSBLAQYU44ACUw5fsyGQK0EdEHqokxKdhdIvO5sKuN2zZfNlaqPk8YkpbHyl7SrLbv6k1JfmpLjxrXjczUm3lY9aVPbSTGNkxvjSucr2dZ89TmpX3WVCAIQqJ8ACUz9zFkRAp0koAQgTUkYGlNVYuD8qExK68qmUnL1+Pqyqa3+LMo7PovP2Y3BMwTaTYAEpt3nR\/QdI+AuyOSlKrtDoXqyX23Z3ZgqSvmTXynuT\/Z429VlT5Prr7NUzIolbc2kXW03XmXaHGwQgED9BEhg6mfOihAoRUAXqqTLVCrlLMNkrRFXfIrikFx\/vM\/ZVMquMq5kXWOyyq3pxsuXbK49qcwyNjkmq+9J69IHAQhUS4AEplqeeINAbQR0qUq6bGe5qNaIK20t1x+PxdlUak68VD0pjalaiicprZG0ubbrc6Wzq5TNSW3F79qUEIBA\/QRIYOpnzopeEGhnELo4k5HrIk3a4zb1qZ2cV7Ytv0kfWifN7sYl+9PGJse4ucnSjZMP1ZP9asue1Di7xrk+V6bZtJ7606Q+NyetHxsEIFAdARKY6ljiCQIQyEBAF7wuekn1DFMYAgEIQOAtAiQwbyGpx8AqEChCQBe+Lv6kZE\/6k03jVCb7ZJctXqoel\/qluM3VZZdf146Xsqs\/KTdGdo2RZFM7qUl9Gqt5ksZJqkvqq0Jxn6o7n1pDbUl1Z1eptuyqIwhAYPYESGBmz5gVIFApAV2SSbkFZHd1lePask+Tm582Tn3SpD7161KX4uNkd5Jd\/ZKzudL1ubbGOKlPcn2qS65fpetzpWySa48rNUaSP0l1jVWptuqS6rKprlJt1REEIDBTAg\/OSWAeUFCBAASqJqBLXZrkV\/1S2pi4XXWntLGyuX6Vasclm1Pcnqwnx6itMa5U3cnZXOnslBCAwOwJkMDMnjErQAACEIBAKATYhzcESGC8OQoCgQAEIAABCEAgKwESmKykGAcBCECgeQJEAAEIvCZAAvMaBAUEIAABCEAAAu0hQALTnrMiUgg0T4AIIAABCHhCgATGk4MgDAhAAAIQgAAEshMggcnOipHNEyACCEAAAhCAQETgnwAAAP\/\/s2+8hwAAAAZJREFUAwAi+0i9iLia1gAAAABJRU5ErkJggg==","height":337,"width":560}}
%---
%[output:9f43bdcd]
%   data: {"dataType":"text","outputData":{"text":"[12:35:57][INFO]  AUGMENT_FACTOR=1: オーグメンテーション無効 (コーパス = 500尋一SMILES)\n","truncated":false}}
%---
%[output:2ce2fd90]
%   data: {"dataType":"text","outputData":{"text":"[12:35:58][INFO]  --- R05 | Section 2: Character Vocabulary  [Research L4] ---\n","truncated":false}}
%---
%[output:446c1e21]
%   data: {"dataType":"text","outputData":{"text":"[12:35:58][WARN]  語彙に想定外の文字が含まれます: [K] -- 生成品質が低下する可能性があります。\n","truncated":false}}
%---
%[output:8ca12a17]
%   data: {"dataType":"text","outputData":{"text":"[12:35:58][INFO]  語彙サイズ: 37文字\n","truncated":false}}
%---
%[output:3e124aff]
%   data: {"dataType":"text","outputData":{"text":"[12:35:58][INFO]  特殊トークン: PAD=1  START=2  END=3\n","truncated":false}}
%---
%[output:2a069078]
%   data: {"dataType":"text","outputData":{"text":"[12:35:58][INFO]  --- R05 | Section 3: Bigram Markov Chain -- A Simple Generative Baseline  [Research L4] ---\n","truncated":false}}
%---
%[output:918d7380]
%   data: {"dataType":"text","outputData":{"text":"[12:35:58][INFO]  マルコフモデル構築完了: 37x37遷移テーブル (500 SMILESから, 23229バイグラム)\n","truncated":false}}
%---
%[output:8db99ed6]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeydC5RkV1nvd88UScg0SYcwjp2ZFgiEC1xAXjLDQsYgXkUUXDBL1AF8gHDRqw6iKLJYisgSJHJdAcEHggoaeTgKosB18RAQFihKBAQFCSINzdCEbpLupMbUZO7+19SenD5zqmqfffauOo9fVn2zX9\/+9t6\/XX3Ov\/ap7uw6zX8QgAAEIAABCECgYQR2Gf6DAAQgAAEIQKAkAdznTQABM+8dYHwIQAACEIAABEoTQMCURkYHCEAAAvMnwAwg0HUCCJiuvwNYPwQgAAEIQKCBBBAwDdw0pgyB+RNgBhCAAATmSwABM1\/+jA4BCEAAAhCAQAABBEwANLrMnwAzgAAEIACBbhNAwHR7\/1k9BCAAAQhAoJEEEDBB20YnCEAAAhCAAATmSQABM0\/6jF2ZwOWXXz6M4dJhYcw\/eZ9x5Wy98kU2Zggj33Ftqi9qd3UulZ8z1TlzdS519dlUbdmyTz60j\/o50zguPy718XF9i3yL6px\/jHRafLWXMTcn9XF5Ugh0nkBEAAiYiDAJlZZAihuBYjrT7JW\/7rrrlB2a8kU2bAz4R7FcN40lUzmburzq5S9TPmvOR23OXHu2nM\/Lx9UpVVmmfN7G1ctPbc40l3ydawtJs\/GUd6ZYLq9U5awV1ald9c5UlrlyNh1XLx+1ybROH5OvM\/lnY7h6UghAoBoBBEw1fvSeIwHdFHRz0BRcqnyRZX2z7eqXtWzbLPIaW+PkU9XJNG+Zy7tU\/rJsm8pqL7KiNvXN1qvs+iqvNqWuTmm+rLqUpjmMMzeu5iRz5Wyq+mx\/ldWercuX1ZavU9mZYowz50NaWwJMrEUEEDAt2kyWUkxANxt3Uyr2KK5Vv0lW3KtcreKrRz5VnUzzlrl8NnV59XU+qpONq3Ntand5pTLFcPUur1RtMrVly+PqVB9qGiPbN19WW75Oc5KpLWvyy9fny1n\/aXnXV2ne1Fd1SmXZvCtrPspjEIBAHAIImDgciTIHArpJTLspjGtXvfpPmrbax1lRv2kx1e5M\/bOxi8qqk6lPNnV51csUR3V5U1vW1C5fWT6vssy1qV82n21TPtQUN28ulurdmK5OZdW7ckiq\/s5C+k\/ro9ia5zS\/YTv\/QAAC0QggYKKhJFCdCOimIqvTjUVzkTlOmp8z1bm8S1WXNfVVm+qUlymvOmeurFTtMpdXmvdTWfUyl8+mLq92Wb6sujKm+eTN9Ve9y8dKNV\/FdaZyPrbasvXKqy7vV1Qu41vUnzoIQCCcAAImnB09Z0jA90YhP5luQLKiKbr2fNu4+ryfT1mxpvm5+Sl15vqorLziuLzK2bxrU51M7bJsXuWMGbXJVKdUpryLpbzqZPm8K8tX+SaYW0eMuWrdeVPcfJ0rqw2DAATSEUDApGNL5BkQ0A1KNww3lMoyVy5Kp7UX9cnWabx8jHyd2lWX7ZfPq935KS+Tj6tTfpzJ18cv31\/9ZKpXKlNesZT6WNZXeRfDp29VH42lMavGyfdXTMWWKZ9vV1n1eRtXLz+1OZsU1\/mQQgAC5QggYMrxwrsKgRr3jXmDUSzZtOVmb3LKO1Nf5dXfpcpnzdUrlb9M+axPUV4+MrUplSmv\/nkbVy8\/tdXdtLamzLXuLJkfBOpIAAFTx11hTjsI6Cakm9GOyoiFMvHzvirLNB2lMs3Vmcpqc6ay2pS6OqUqO1O5rClmvk+ZeOqfN8XL17my2pypTmO5cuxU8UNjqq\/m5kzlfKxsm9pdOe8XWlY8xQ3tTz8IQKCYQJcETDEBajtLQDcW2bSbi3yc5X1Vzts4oIohX7UrVVmmct7G1Ts\/tTtTLFfvUtVlzdW7Pipn8ypXMY2leC6G8nlTW77OldVWZK7dpfLJ5lV2pjm4fDZVvTNX72Iozbe5stqcuX4uHVfv2l0qP8VzZVIIQCAeAQRMPJZESkRg2g0gtF39ZNOmLR9n03zz7ern6rJ51ak8yeTjTH4ur1RlZyr7mPPPp+P6ym9cW1F91l\/5MpaNp36urPw4cz4haTbmuP6TfCa1ZePJL1smD4FmEqjnrBEw9dwXZgUBCEAAAhCAwAQCCJgJcGiCAAQgAIH5E2AGECgigICxVFZXVw0GA94DvAd4D\/AesLeEUq\/Y75lSg3fcufMCRm++\/\/2Qh5jDhw9jMOA9wHug4D3AtaFL18fLLrts+IHWRxvo\/vHsZz876nvmh37oh8aOry+FOyua36S2Iv+m1yFg7OnLpy64wDxjfd08b21tqh3Z2Bjuua+\/Yp5v4\/pabxT\/PDsf3z7yO23H8LJR\/NM2vpf\/KO66TX3thtEYG3YM3z4nbHxf2xzFv97G9+0jv0fbMXzsAaP4h218H3\/n8z9tfF87MBrj7nYM3z5ag6+FMkod3\/s9N+JT9n36dbsHvnbTaIwb7R749vmqje9rN47ib9r4vn3kd4Mdw8duHsXftvF9\/J2P78+k\/EJ+lnfb+fvartEadtk1+PaRX6r3qX5uLrD3g+FF3uMfCZgPf\/jD5qqrXmyuueZ1le3YsZ82ilc0tMSJvhTuTOWsn8rj2rJ+bcp3XsC4zbxXv2\/u7WHyUx+lPv7y2WXj+tpu66v4vv7O77Tt52PG+im+j2\/W56TtV8Y0Rr9EH\/n6mubh4vv2kd+ynY+vKb6vr\/O7yMb3tYutr8bw8Xc+WoOvhTJKHT\/7npqUD32f3mK5ljHtwaBEn\/+2vr7m9kCpbx\/5aT4+pnVq\/kp9\/J2P5lPGNIbeF759FiyjMqb4Zfzlq\/n4mOas+D6+8nH+6lPGDh58kDl0qLopTplxu+7bWgEjNeos5ibvHQyMTmGUxozrYi3Y+DqFUerqYqanbfzT+tRj05hxs7EGNrY+uZ2yabY+Vl7x9UlJaayY2Th3sPPWKcyiTbP1MfPn29g6hVEaM66LJTYpGaWOP4v36a12D3QKk+p9qrg6hVHq9iVmqvnrFEZpzLjZWNrnlD\/Lxu6BTmFSXe80\/5Q\/B7exOmWzgwimODZMwEunLynueQFTmVmXVgoYbaI205nKsYhKuBzZ3IwV7pw4+kG+3ebmOfXRKuwF4\/TmZolw5V11wb5hc7N8R88euih9fXPT07u8m4TLAzc3y3cs0UPCZWVzs0SPcq6pGaWOrxvbLN6nN21ulgNbwls\/BzdubpboUc5VwuXmzc1ynUp6aw0pf5Z1vdu1uVlyVv7uyd+nZ6dSXbysrv6XjRYuYGznHf+zVpXbbq0TMBIrEi7ZjVNZ9dk68hCAAAQgAIE4BCQ8qomY48ffYo4efXrwdLp4j6u9gAnezVxHiZhcFUUIQAACEIBABALVxIsxA3PkyKPMsWNPHTsX3cMkUpyp7JxVp7JSmfKurc1pZwTMtE1c7\/WMbJof7RCAAAQg0C4CPXv9l81zVQcOLJuDBx8wcQoSJs6yjqpTWalMeWNM65NdrV\/haIFSpaNsYfLC5WVzbGXFHF9aKmynEgIQgAAE2klgz+Ki2W+v\/\/vsfSBshdUfIekUxhjFCZtBF3t1RsBM21z3d10Ob21Nc6UdAhCAAASmEWhQ+7a97utvy+g3lsKmXf0RkrGPkQwCphT+1gkYHZ\/lT1tUVv0kMu7vuui3jCb50QYBCEAAAu0ioN9WqvJ3YM4IjxgihhOYMu+s1gkYLV5iRaLFmcqqxyAAgc4QYKEQmCGBGOJFMRAwZTatlQJGACRanKmMQQACEIAABNIQkPCQAKlqipNmhm2M2loB08bNYk0NIsBUIQCBDhGoKlxcfwRMmTcNAqYMLXwhAAEIQAAC5xCQ8HAipEqqOOcEp2IMAQTMGDANr2b6EIAABCAwMwJVREu2LwKmzJYhYMrQwhcCEIAABCBwDgEJj6wQCc0rzjnBqRhDII2AGTNYnav1v9H6rJ1gCvs3Gze1fcGOkdIutPFTmg2f\/HWRHSGl6U8gprS9dv6pbbcdI6U9zMZPaXex8VPaBTZ+attjx0hpukWmNN1UUptFVLNXqGDJ99PO1GxpNZ6O3mc1nh5TgwAEIAABCNSdgIRHXoyElE+Zuq+0TvNDwNRpN5gLBCAAAQg0kECIWCnqIyHUwOXPacqtFDD6A3Z5nkV1eR\/KEIAABLpNgNWHEZDwKBIkZesUJ2wGXezVSgGjjUSwiAIGAQhAAALpCZQVKuP8ETBl9qq1AqYMBHwhAIF6EGAWEIAABHwJtFbA6H8jwCmM79sAPwhAAAIQCCegk5Nxpypl6hUnfBZd69laAVN2Izd6PbNprWw\/\/NtEgLVAAAJdJNCz135Z+NrLiJRJvgiYMnuwq4xz03zLnMK8ZnnZvHRlxbx7aalpy2S+EIAABCBQgcCexUWz317\/99n7QFgYCY9JwsS3TXHCZtDFXq0WMNpQXxHz+PV185S1NfPArS11m4sxKAQgAAEIzJ7Atr3un7DX\/82NjcDBfQXKND8ETJkNaL2A8YVx137fyJYGeoP59sIPAhCAAASaTmBgr\/t9ew84aS1sLRIeundUNcUJm0EXe2UETHuXr1OY9q6OlUEAAhCAwHwJVBUurj8Cpsw+tlLAFAmWoroyoPCFAAQgAAEIFBIwEh5OhFRJFad4BGrPJdBKAXPuMqmBAAQgAAEIpCJQRbRk+04WMPrTIM6KVjKprci\/6XUImKbvIPOHAAS6ToD1z52AhEdWiITmFad4MRInepLgTOWsp8rj2rJ+bcojYNq0m6wFAhCAAATmQCBUsOT7jRcwc1hU7YdEwNR+i5ggBGpOgOlBoPMEJDzyYiSkrDhhMHX6olMYmfJhUZrVCwEz2q8P2fTvEpkN2\/jXjXYFKc2GT\/56ph0hpb3ic8aktHU7\/9R2OztGSnuTjZ\/S\/s3GT2kpfwZc7NR7bBElfW3a6KnNDlGzl4RHNVtd\/bpd063Wwl5OuEi8KB8WpVm9EDDN2i9mey4BaiAAAQjMmYDES8iJy219jh\/\/tDl69P\/NeR3NGh4B06z9YrYQgAAEINBCAkeO3M0cO3bfsStzJys6XZGp7JxdWaks2+Z82pi2VsBoE50l3TiCQwACEIBAxwncdpJiTFj+wIHzzcGDd5rIUcLEWdZRdSorlSnfBWulgJFw0SY6U7kLm8kaIQABCEBgHgSqP0I6I3wUZx7zn8+YVUdtnYCRWJFwyYJRWfXZOvIQgAAEIACBOATCTl3OiJZsXwRMmf1onYAps3h8IQABCECgqwRirlvCIytEQvOKE3Ne7Y6FgBnt7829nulbGxVJIAABCECgIwR69tovC19uqGDJ90PAlNkDBMyI1j8vL5sPrKyY65aWRjUkEIAABNIRIHJ9COxZXDT77fV\/n70PhM1KwiMvRkLKihM2gy72QsCMdv3e6+vmgWtr5rKtrVENCQQgAAEIdIHAtr3un7DX\/82NjcDlhoiVoj4ImDIb0DoBU\/SFXX2BV\/WTwFzS7xvZBQO9qSZ50gaBNhBgDRCAgCMwsNf9vr0HnLTm6sqlEh66d1Q1xSk3cpe9WydgtJkSKxItzlRWPQYBCEAAM5HurAAAEABJREFUAhCIT6CqcHH9ETBl9qaVAkYAJFqcqYzViwCzgQAEINAeAhIeToRUSRWnPVRSr6S1AiY1OOJDAAIQgAAEzhCoIlqyfREwZ3j6\/dtRAeMHBy8IQAACEIDAdAISHlkhEppXnOmj4XGGAALmDAf+hQAEIAABCAQSCBUs+X4NEDCBhFJ0Q8CkoEpMCEAAAhDoEAEJj7wYCSkrToewVVwqAqYiQLpDAAIQgMDMCDAQBM4SQMCMUFxkU\/0N3hRmQzf+dTu7gpRmwyd\/nXq0MSnt\/nc1JqXtt4RSW9+OkdKWbPwmm51+8pc+g6e01Au4nx0gtdkhavYKOW0p6qOdr9nSajwdBEyNN4epQQACNSPAdCBQSEDCo0iQlK1TnMIBqCwg0FoB4\/6InUsL1k4VBCAAAQhAIAKBskJlnD8CpsxmtFLASLS4P2LnUtWVAYMvBGpIgClBAAK1JCDhMU6UlKlXnFousJaTaqWAKSItIVNUTx0EIAABCECgGoEyImWSLwKmzD60UsBIrHDiUuZt4OmLGwQgAAEIFBCQ8JgkTHzbFKcgPFWFBFopYLRSJ2IkZGSqwyAAAQhAAALxCfgKlGl+CJgye9MkAVNmXUNfiRhn00TMdq9nbrI27Mg\/EIAABCDQGQI9e+2XhS9YwmOaOPFpV5zwWXStZysFzDSxUrTJ71teNm9fWTGfXFoqaqYOAhCAAARaSmDP4qLZb6\/\/++x9IGyJPuLEx2eygNG9zVl+nq7epTvb21lqpYAJ2aoHr6+bw2tr5i5bWyHd6QMBCEAAAg0lsG2v+yfs9X9zYyNwBRIePgJlmo\/iFE9BwsQ9UVCqctZTdc6y9W3Ot1LAaBO1uVlT3aSN3NvvG9mFA73BJnnSBgEIQAACZQjU3Xdgr\/t9ew84aS1srrpvxLDxAsZ3XrrvTbvf+caqu18rBYygawOzpjoMAhCAAAQgEJ+AhEc9BEz8tdU3YmsFTH2RMzMIQGC2BBgNAqkJVBcvq6u32klKCNmElxcBBIwXJpwgAAEIQAAC6QgcP36eOXr0DpUG6NLjI4FCwIgCBoGEBAgNAQi0nYBOTqqdwhw5crM5dmx7LCh9JUICxZnKzll1Lt+lFAHTpd1mrRCAAAQgkIBANfFizMAcOHDSHDzYnzg3iRZnWUfVqexS5btgCJjW7zILhAAEIACBtASqn8BIxBijOGln2qboCJjRbr7Opq9MZDZs41+32BWkNBs++Wv324xJadeevtmktC9aQqnNDpH0db2N3mSz0+c1hcC7bHtqs0PU7FX9BMbYUxiDgCm1r8kFTKnZ4AwBCEAAAhBoGgH3C0Q6QKliitO0tc9xvq0VMPpSU97myJmhIQABCECgrQQkPGLY6R2AKEwh0FoBo3XrC01ZUx0GAQhAAAIQiEqgyqlLvm\/UibU7WKsFTLu3jtVBAAIQSEiA0P4EdPqSFyIhZcXxH7XzngiYzr8FAAABCEAAApUISHjEMB4hldqGVguY7HdgSlHBGQIQmDcBxodAcwiEnLaM69OcVc99pq0WMGW+\/7K71zOyue8IE4AABCAAgZkS6Nnrvyx4UJ2+jBMkZeoVJ3gS3evYagFTZjsvWV42d1pZMXuWlsp0w7etBFgXBCDQGQJ7FhfNfnv932fvA0GLlvCIYTxCKoUfATPCdcP6utlYWzP9ra1RDQkEIAABCHSBwLa97p+w1\/\/NjY2w5ZY5ZZnmGzaDTvZCwIy2\/b\/7fSM7NdBfVBxVzi9hZAhAAAIQmBGBgb3u9+094KS1oCF1+jJNmPi0K07QBLrZqbUCRt9\/6eaWsmoIQAACEIBA+wkUC5j2r5sVQgACEIAABOIQ0MlJDOM7MKX2AwFTChfOEIAABCAAgRyBzOMhUzWfC01xPAEEzHg2tEAAAhCAAASmE9DpS1Xhov6KM300PEYEEDAjECQQgAAEmk+AFcyFgIRHDOMRUqntQ8CUwoUzBCAAAQhAIEdApyexLBea4ngCCJgRm09aEtuJ7JAdI7U9zY6R0m5n46e0S2381GaHSPravXB7k9KSTn4UvOoeT+s\/GoZkAoGP2raUZsMnfe2x0VObHaJerxinL4rBCUypfbW37FL+OEMAAhCAAAQgkCUg8RHjBEZxsnHJTySAgJmIh8ZmEWC2EIAABOZAIIZ4cTHmMP2mDtkJAXP55Zc3dX+YNwQgAAEI1J2ATk5iGI+QSu10JwRMKSIVnOkKAQhAAAIdJCDx4k5QqqSKMwGfPow7K3JzbUqL2ttW13oBo43kfyvQtrct64EABCBQIwJVREu+75hluXuZ7mcylbOuKqveWbatAfmgKbZewARRoRMEIAABCEDAl4BOTmJYxUdIEjEy32k33Q8BM9rB1V7PyEZFEghAAAIQ6AiBnr3+96wFL1fiJX+SElJWnOBJGONOX7oiYhAwozfL0X3L5vD+FXP1xUujGhIIQAACEOgCgT2Li2b\/yorZt7w8t+WufrU3t7GbOjACZrRzV12\/bq45sWaObG+NakggAAEIzIQAg8yZwPbWljmxtmY2NzbCZhJy2pLrc\/x9i+boi+YnoMIWPt9erRcwOlLzOU472O+bQ9YODAbz3RFGhwAEIACBmRIY2Ot+317\/T1oLGliPfirakYdumWOPHS+g3L1M9zOZym6urqxUlm1zPm1MWy9g2rhprAkCUQkQDAIQqEZA4iV3omJKlg9cMjAHr+hPnIeEibOso+pUVipTvgvWCQGjDZUq7cKGskYIQAACEJgxgZJiZaK4mfHUmzxcJwSMNkgiRilWOwJMCAIQgECzCegEJoZV\/DXqZkMsP\/vOCJjyaOgBAQhAAAIQ8CAg8RLjFEZxPIbD5QwBBMwZDvwLAQhAAAIQCCMQQ7y4GGEz6GQvBEwnt51FQwACEIBANAI6OYlhDXuEFI1fYCAEzAjch+yb7+8Smf40Xmr7gl1HSrNoTErbtPNPbQ+zY6Q0G77xr1vsClKaDc9rCoHH2vaUZsMnfT3cRk9tdoh6vXRxdCcoVVLFqdfKaj0bBEytt4fJQQACEIBAMYEa1VYRLfm+NVpW3aeCgKn7DjE\/CEAAAhCoNwGdnMQwHiGV2ufaCRj9vRZn2ZWoLlsuk6\/St8w4+EIAAt0hwEohcJaAxEv+JCWkrDhng5KZRqB2AkYT1t9skSmPQQACEIAABGpNIESsjOtT64XWa3K1FDCxEUkMcQoTmyrx5kuA0SEAgdoQ0MlJDOMRUqktra2AQXCU2kecIQABCEAAAp0iUFsBo12YpYj5aq9nZBoXm04ADwhAAAJtIdCz139Z8Hp0+jLukVCZesUJnkT3OtZawMzy0c9LlpfNL6ysmLcsLXXvXcCKIQABCHSYwJ7FRbPfXv\/32ftAEIYyImWab9AEutmpVgKm6MQlK2LUfsYuN0pjbtlT19fNL6ytmYdtbcUMSywIQAACEKg5gW173T9hr\/+bGxthM9XJSQzjOzCl+NdKwEisFM3e1St1VuQ3rk5iR\/3Gtav+f\/T75p7W7jQYqIhBAAIQgEBHCAzsdb9vr\/8nrQUtWeJl2smKT7viBE2gRKcWudZKwLSIK0uBAAQgAIGuEPARJ74+XWEWYZ2NFTDTTlQcG5\/TF+dLCgEIQAACSQm0M7hOTmIYj5BKvT9qK2B8Bcq01caKM20c2iEAAQhAoKMEJF58T1gm+SlORxGGLLuWAkanJrKQBdEHAhCAwFgCNEAgBYFJoqRsW4r5tTRm7QSMTkycZZmrLlsmDwEIQAACEKgFAZ2cxDAeIZXaztoJGM3e5\/TFx0exMAjUiABTgQAE2khA4qXsSUuRv+K0kU+iNdVSwCRa68SwT7Stj0xk77Bxm25FP2tNq\/uA3YeUZsPzgkBlAl+wEVKaDZ\/0NYtr3anTp00Ke9d73hPGRsIjlk2YgT64O8u7uXqX5tvbWEbAtHFXx62JeghAAAIQiE8g1qc5iaAxs5Mw0VcpnKmcd3VtSvNtbSzXVsBoc5zlwau+KxuUXztlCEAAAhCoGQEJjxgiRnEqLE33RlmFEI3qOksBUwqMBIozbYisVACcIQABCEAAAh0ikL1ndmHZtRUwWfjZTZGQUTnbTh4CEIAABCAwNwI6Oaloqzf2jFGMwkVMr+zifbFWAkbiRDZ9q\/w9YsfzHxlPCEAAAhDoBIEIj4+OX7dojr5nORhXF+91tRIwUpCy\/A5qY2Rqkymf96EMAQhAAAJpCBB1CgGdnFQUMUdWtsyxe26MHcjd+3T\/k6nsnF1ZqSzb5nzamNZKwGQBaxOcaTNk2fZpeddXftm8ykXW6\/WMrKiNOghAAAIQaC+B1dVVIwteoQRMRTtwwcAcvLQ\/cQq6DzrLOqpOZaUy5btgtRUw2gRn+Y1QvURJvj5blo9MdUplyo+zfcvLZv\/Kirl4aWmcC\/UQgMBcCDAoBNISOH78uDl8+LA5evRo2EAVT1+M6y8RFDaDTvaqrYCZ9W5cv75uTqytme2trVkPzXgQgAAEIDBHAkeOHDHXXHONOXbsmAn6T8LDiZAqqeIETaCbnVovYKadvLht7\/f7RjYYDFwVKQSGBPgHAhBoN4EDBw6YQ4cOmYMHD5qg\/yQ8YlnQBLrZqZYCxkd0+Ph0c0tZNQQgAAEIzJRAlVOXbF+JoJlOvNmD1VLAZJHquy5Zy7Z1I88qIQABCECg1gQkPLJCJDSvOLVeaL0mV1sB40SLTlqypvp6IWQ2EIAABCDQaQISHrGs0yDLLX6qgCkXLq63hEs+ouoQMXkqlCEAAQhAYG4EQk9c8v0kgua2iOYNXEsBI4EioTIOp9rkM66deghAAAIQgMDMCEh45MXIKWPO\/nq0b5vizGzSzR+olgKm+VhZAQQgAAEIdIaAhEcs6wy06gutrYDRCUvW8kvVKUy+jjIEIFBvAnvs9FLapTZ+Sks5dxfbLiHOq81RDi8Yk8KOPSKMmu8JyzQ\/iaCwGXSyV20FjARK1iaJmU7uHIuGAAQgAAEIdJhALQWMhIsES3ZfVOcs35b1Iw8BCNSCAJOAQHcI6ORk2umKT7vidIda5ZXWUsBoVRIrEioylTEIQAACEIBALQlIeMSyWi6wnpOqrYARLokYmURM1lSndgwCYwnQAAEIQGBWBHxOV3x8JIJmNecWjFNrAeP4SrBkzdWTQgACEIAABOZOQMLDR6BM81GcuS+mOROopYDRacs0hD4+02IkbCc0BCAAAQh0hYCERyzrCrMI66ylgMmvK0SsqE\/e8nEpQwACEIAABCoTmHay4tsuEVR5Mk0P4D\/\/RggY\/+Xc5pl95OTyt7Wem+v1ekZ2bgs1EIAABCDQZgKrg56RBa9RwsNXpEzyU5zgSXSvY60FjDtB0ba4vEtVF9P2LS+b\/Ssr5uKlpZhhiQUBCEAAAjUncPymRXP4yyvm6PqyCZqqhEcsC5pANzvVWsBkT05c3qWxt+v69XVzYm3NbG9txQ5NPAhAAAIQqDGBIxdumWv2rpljF22EzXLSqfLc9DIAABAASURBVEqZNomgsBl0sletBcwsd6Tf7xvZYDCY5bCMBQEIQCBDgOw8CBzoDcyh8\/vmoLWg8SU8ygiVcb6KEzSBbnZqhIDRqUs3t4dVQwACEIBA7QlIeMSy2i+2PhOslYDJfr8lmy\/ChagpokIdBKoRoDcEIBBAYNyJStl6iaAJw7v7otIJbmZa+6S+TWqrlYCRKJEJoFKZNmKcyQ+DAAQgAAEIzJWAhEdZsVLkrzhjFqL7oO6JzlQuch1XX+Tb9LpaCZgimG6z1ObyLlUd1iYCrAUCEIAABEIJSLzo\/hjav2n9ai9gHFBtijbHlUkhAAEIQAACtSCgk5NYFrgg3R91nwzs3shujREwoqvN0SYpn8KICQEIQAACEChNoOhxUMm61Vt6xkgElR78tg66P8pU41Ll22q1FDASKuOAT2ob18en\/lnW6QWJ7AIbN7Xtt2OktN02fkqz4ZO\/VuwIKe2QjZ\/SbPjkr5R7rNjbdgUpLfXPWd\/OP7XdxY6R0mz4pK89Nnpq2\/1+Y1LYIz9mJx\/yOm07SXxUsOO3LJqjNy\/bQGEv3RudKYLySmdkcxmmlgJmGgkpS9k0P9ohAAEIQAACyQmUPG0xBf5HFrbMsd3j\/5CeBInue85UdutSnct3Ka2VgNEmjLPspmQ3Lls\/Lq+Y49qohwAEIACBhhOY9\/QLBEmRSJlUd+DWgTlodL43fjG69znLeqluUjnb1qZ8rQSMwLqNyKcSIVmTr4+pj48fPhCAAAQgAIEgAhEeIQ2\/\/6JHUEET6Gan2gmYcdsgQZO3cb7ZevXJlslDAAIQiEyAcF0nEOEEZng6g4Ap9U5qjIDRSYqs1OpwhgAEIAABCKQmgIBJTbgwfu0EjBMp+VQnKTJXX7gaKiHQRQKsGQIQmC8BHiHNhX+tBIwEyjhzdNSeQsTc2OuZLWtuHFIIQAACEOgGgZ699suCV8sJTDC6Kh1rJWC0kLw4yZZdPoWIedvysnnDyor556UlTQPzJ4AnBCAAgUYT2LO4aPbb6\/8+ex8IWggCJghb1U61EzBVFxTa\/\/D6unn02pq5x9ZWaAj6QQACEIBAAwls2+v+CXv939wY\/3dYJi6LR0gT8aRqrKWA0UmLMy08m1dZplMYpSbSP8v9vpEtDgaRIhIGAhCAAASaQGBgr\/t9ew84aS1ovpzABGGr2qmWAkbixJkW6PJKJWZUV8bUr4w\/vhCAAAQgAIG2E2j6+mopYJoOlflDAAIQgECHCOjvt8Q4hVGcDmGrutTaCZj8acm0clUA9IcABCAAgXkQaNGYEh6xrEVYUi+ldgIm9YKJDwEIQAACEIhKIMbpi2JIBEWdWLuDIWDavb+sDgIQGEOAaghEIyDxEcMQMKW2BAFTChfOEIAABCAAgRwBfo06B2Q2RQTMiPMNNt1MZDGE+bQYmn9Ku9CySWm7bfzUdqMdI6VdaeP7mzFlfc0M\/tMFIaXd064hpX3Rxk9pF9j4qe16O0ZKs+GTvvba6KnNDlGv17QLtG87JzCl9lXXqlIdcIYABCAAAQhA4DYC0h2+GmWSn+LcFpXcNAKtFzD6uzGyaSC61s56IQABCEAgDgEJjximJ1FxZtSNKK0WMBIu+jVsmfLd2FJWCQEIQAACsyQw6VSlbNss5930seYkYJqOjflDAAIQgAAEzhDQ6UtZoVLkrzhnIvKvD4FWCxidvPhAwAcCEIAABCAQSkDCI4Z5PUIKnWQL+7VawLRwv1gSBCAAAQjUjEDRaUpoXc2WVuvpdELA6Psv005jtns9c5O1Wu8Wk4MABCAwXwKtHL1nr\/2y0MXp9CVUsGT7KU7oHLrYr\/UCxke8aOPft7xs3r6yYj65tKQiBgEIQAACHSGwZ3HR7LfX\/332PhCyZAmPGDbtEZLuZ86K5jmprci\/6XWtFjDazGknL24DH7y+bg6vrZm7bG25KlIIQKBuBJgPBBIQ2LbX\/RP2+r+5sZEgepyQ7n6me5pM5WxklVUvUz7b1tZ8qwWMNk0b6Uzlcba33zeyCweDcS7UQwACEIBACwkM7HW\/b+8BJ62FLC\/7GKhqPmR89ZFwUdola7WA0YZmrUsby1qTECAoBCAAgXMI6PFRVeGi\/opzTvCSFfrArvteyW6NdG+1gGnkjjBpCEAAAhBoFAEJj6r2pV7PTPsOjA8UiReJGB\/fpvsgYJq0g8wVAhCAAARqR0CnJ1XtbYuL5ljgl4gFpCuiRWt1hoBxJEghAAEIQAACAQR0+lJVwPyvrS3z5AlfInYnKxIqMpXdVF1ZqSzb5nzamJYRMG1cP2uCAAQgAAEIVCIgAVPV9g4G5n5TvkQsYeIsO2HVqaxUpnwXDAHThV1mjRCAAAQgkIzA9NMXY3x9kk2yhYERMKNNPWDTuyQyGzb56zw7Qkq7xcZPab4\/3FX8LrBrSGmp3j8urp1+8lfKPVbsz9gVpLS9Nn5K27bxU5s4pTS7hKSv3TZ6arND1OpV9fTF9Y\/xJd5agUk8GQRMYsCEhwAEIDBvAoyfloAESJUPV66v4qSdabuiI2DatZ+sBgIQgAAEZkzACZAY6Yyn3ujhWi9g9I1sWaN3iclDoNEEmDwE2k1AJycxjEdI5d4nrRYwEi76RrZM+XJo8IYABCAAAQhMJyDxEuP0RXGmj4aHI9BqAeMWSdptAqweAhCAQEoCMcSLi5Fynm2L3WoBo5OXtm0Y64EABCAAAQhAwJhWCxhtsB4dyaaJma\/3euYGa+oT14gGAQhAAAJ1JtCz135Z6Bz16CeG8R2YcjvQegEj4SKTiJmE5o3Ly+ZVKyvmg0tLk9xogwAEIACBlhHYs7ho9tvr\/z57HwhZmsSLewRUJVWckPFb22fKwlotYKaJliybR62vmyesrZn7bG1lq8lDAAIQgEDLCWzb6\/4Je\/3fnPD\/IpqEoIpoyfedNA5tOwm0WsDsXOrk0kq\/b2QXDQaTHWmFAAQgAIFWERjY637f3gNOWssszDurk5MYxiMkb+RDx1YLGPfoSCcxyg9XzD8QgAAEIACBiAQkXvInKSFlxYk4rdaHarWA0e5JuMiUxyAAAQg0hgATbQyBELEyrk9jFl2DibZewNSAMVOAAAQgAIEWE9DJSQzjEVK5NwkCphwvvCHQFQKsEwIQ8CQg8TLuRKVMveJ4DombJYCAsRB4QQACEIAABEIJlBEp03xD59DFfgiYLu56E9bMHCEAAQg0hIBOTmIYj5DKbTgCphyvIO9Lba\/U9pXTjzQpbdqnhqrtFlHy15ftCCntGTZ+SrPhG\/+q+j6Z1n\/dEkppNnzyV9+OkNJs+KSvz9roqc0OUauXxMu096ZPu+LUamE1nwwCpniDqIUABCAAAQh4EfARJ74+XgPiNCSAgBli4B8IQAACEIBAGAGdnMSwdjxCCmMY0gsBE0KNPhCAAAQgAIERAYkX3xOWSX6KMwpJ4kEAAeMBCRcIQAACEGgGgTbPUn9V3lnROie1Ffk3vQ4B0\/QdZP4QgAAEIDBXApNOVcq2jVuIxIn+qrwzlbO+Ko9ry\/q1Kd9aAaPNzFubNo61QAACdSTAnLpIQI9+YhjfgSn37mmtgHFKNJtOQvP1Xs\/cYG2SD20QgAAEINA+Aj177ZeFrkzipexJS5G\/4oTOQfe60L5N7ddaAVN2Q964vGxetbJiPri0VLYr\/hCoDQEmAgEIlCewZ3HR7LfX\/332PlC+tzFFYqRs3desiFKfkPGzffTkoStiprUCRpuYt+wm5\/OPWl83T1hbM\/fZ2so3UYYABCAAgRYT2LbX\/RP2+r+5sRG0Sp2cVLWPWxH1+kAB5Sate15XxIvW3FoBo03MmxY8zlb6fSO7aDAY50L9VAI4QAACEGgegYG97vftPeCktZDZS7zo9KSK3cuKqEMTBJTuZxIozlR2c1VdNp8tu\/o2pq0VMG3cLNYEAQhAAAL1I1BFuLi+e6yIumyKgJJocZaloDqVlTpTue3WKgHT9s1ifRCAAAQgUD8COoGJYfwWUrm9RcCU44U3BCAAAQhAYAcBiRd3klIlVZwdgWdXaORICJhGbhuThgAEIACBuhCoIlryfeuypibMAwHThF1ijhCAAATaTKDha9PJSQzjEVK5NwICphwvvCEAAQhAAAI7CEi85E9SQsqKsyMwhYkEEDAjPE9+nDH\/50lp7It3Nia1nbfwLpPS9IOV0nbbfcCMgcFcGMCdn7\/heyD0hhjz2mi3gpcngdD98gyPGwQgAAEIQAACEIhPAAETnykRIVCOAN4QgECjCYQ8Lirqo5OcRoOY8eRbL2DcXyR06Yz5MhwEIAABCLScgIRHkSApW6c4LUcVdXmtFzBRabUzGKuCAAQgAIEKBCQ8YlmFaXSua2sFjE5cZNrRfKo6DAIQgAAEIBCDQNmTlnH+EkEx5tOVGPMXMIlIZ\/9\/EMprGJcqj0EAAhCAAARiEJDwGCdKytQrToz5dCVGawVMVzaQdUIAAhCAwHwJSHjEsjIr6bpvqwWMHh3p1MWlkzZ7td8zqyd7k1xogwAEIACBFhLY3esZWejSypyyTPKVCAqdQxf7tVbASLRoQ7Opy6s+b0c\/sWwOf2TFXP1fS\/kmyhCAAAQgcA6B9lTsWVw0yysrZu\/ysgn5T8JjkjDxbVOckPG72qe1AkYnL9rUbOryqs\/bVVesm2vus2aO7NvKN1GGAAQgAIEWE9je2jLra2vmho2NoFVKeMSyoAl0tFNrBUzZ\/Tx4cd8csnbg\/EHZrvhDAAJzIMCQEIhF4NRgYE72+0MLiel7wjLNTyIoZPyu9mm1gHEnLi7t6iazbghAAAIQSEdAwmOaOPFpV5x0s2xf5FYLmPZtFyuqDwFmAgEIQOAMAQmPWHYmIv\/6EEDA+FDCBwIQgAAEIDCGgM\/pio+PRNCYIaguIICAKYDShCrmCAEIQAAC9SAg4eEjUKb5KE49VtSMWSBgmrFPzBICEIAABCAAgQyBQAGTiUAWAhCAAAQg0GECOjmJZZMw6m+ZOSvyU1tRfVvrEDBuZ\/\/vq4153VuT2D0+b0xq05\/fS2kOU6p02tEq7cbAAAa8B9K+ByRCQq5xpfbFDjDOf9L4Eif6jVpnKttQZ1\/58tmGFmcQMC3eXJYGAQhAAALpCUh4jBMlZeoVJ3S2EjahfZvarxMCpovKtKlvSOYNAQgkJUDwBAQkPGJZgum1NmQnBExrd4+FQQACEIDA3AmUOWUZ53tzr2ckgua+mAZNAAHToM1iqhBoPAEWAIEWEpDwGCdMfOu\/trhoPhf4P5NsIVKvJSFgvDDhBAEIQAACECgmIAFT1S7a2jKXTvifSeo7Lvo6hDOV3WxU5\/JdShEwXdpt1goBCEAAAtEJnLIRq9quwcBc0O\/bSONfEi3Osl6qU9mlynfBEDCjXV5dvd6srn5tVCKBAAQgAIGuEOj1ekYWul6dvlQVMOqvOKFz6GI\/BMxo148efbk5fPj55uqr3z6qSZAQEgIQgAAEakdgz+Ki2b+yYvbyQ\/grAAAQAElEQVQFfgdFwiOW1Q5OjSeEgBltzlVXPdFcc81PmyNHDo5qSCAAAQhAoAsEtre2zIm1NbM54Tsokzjo9CSGSQRNGqfLbUVrR8CMqBw8eIU5dOgKc+DAHUc1JBCAAAQg0AUCg8HA9Pt9c9JayHolPBAwIeSq9emMgNG3tGXVcNEbAhCAAAS6R2DyiiVgYtnkkWjNEuiEgNE3s51lF08eAhCAAAQgAIFmEuiEgGnm1jBrCEAAAmcI8G+9CcR4fKQYOsWp90rrNTsETL32g9lAAAIQgEDDCEh4SIBUNcVp2NLnOl0EzFzxMzgEmkCAOUIAApMISHjEsknj0LaTAAJmJw9KEIAABCAAgVIEqp68uP4SQaUG7rgzAmb0BrjbXZ9qdi88Jol91o6R2q63Y6Q09wOWKrXTH\/uK1XDq4caktEvtRFOaDd\/416vtClLac238lHZ\/Gz+12SF4NYzAaTtfiY8YZkPx8iSAgPEEhRsEIAABCECgiECsD3YSQEXxqSsm0BkBE\/43YIrBUQsBCEAAAhAQAQSMKMzeOiNgZo+WESEAAQhAoAsEeIQ0ZpcTVyNgEgMmPAQgAAEItJsAJzDz2V8EzHy4MyoEIAABCKQlMLPoCJiZod4xEAJmBw4KEIAABCAAgXIEeIRUjlcsbwTMiGSv1zOyUZEEAhCAQDUC9G4MAV37ZaET5gQmlFy1fgiYEb99y8tm\/8qKuXhpaVRDAgEIQAACXSCwZ3FxeP3XfSBkvQiYEGrV+yBgRgyvX183J9bWzPbW1qiGBAKNJsDkIQABTwK67uv6v7mx4dljpxuPkHbymFUJATMi3e\/3jWwwGIxqSCAAAQhAoAsEdN3X9f+kvQ90Yb1tWWPrBYz+gJ2sLRvWmHUwUQhAAAIdIcAjpPlsdOsFzHXXXWeczQcxo0IAAhCAQJsJ6H8BEEPEKE6bOcVeW1sFTGxOZ+Ppm+r6oq\/Ss5URM4rb5PhC0fQ1rA565uobloxSrSeFLfR65rylJaM0Rfym78Gm5fPepSWjNAUfxdy2Y3zMjqFU5dh2q41\/s42vNHZsxUu9x7MYI\/UaUscXI5mERyxTPMyPwC4\/N7wcAf1ALF1yiStGT5seX0CavobVUxIw6fZYjHbZm9t5vI+EotAkXN6bkI8G3bJ78PGEY0i49BPGT\/1zJkapx2h6fDGSxTh9UQyJIMWbrzVndATMaK\/0g+RjI\/fh34zx8S\/r0\/T4Wm9d16ATFR9z85eQ8fF3PjpN8TU3hoSMbx+x9TUX39e\/rF9ofAkTH3PxfXyzPjpN8TU3hoSMbx+JEl9z8X39nZ\/vXrj4vv4hfqnHqFt8N5+yqX6G7U3BVDUETDnyu8q5t8\/7wIEDw98+0u\/\/6+\/ATDP5iYLSab4h7Yrb5Phac13XcPjLK8bHjq4vawuMUh9\/57NnZcX42u2Xz4yh1LeP2PpaXffgZZaRj712xEepj7\/zebON72vvHI2h1LfP1218X7txFF+pbx\/51WWPNY95vI80biwrO3\/567eRdF8YXgSm\/CM\/+e9dXjbL9r1R1fYuLw\/vR4o7ZWiaLYFd1jr90hvlH\/7hH8w111yDwYD3AO8B3gMdfw\/ofuB7U0xx\/ygzvu882+rXeQGjjdWb8NChQwaDAe+Brr8HWH\/XfwZ0P9B9wdfkH5OZ4vmO3XU\/BEzX3wGsHwIQgAAEINBAAgiYBm4aU24vAVYGAQhAAAJ+BBAwfpzwggAEIAABCECgRgQQMDXajPlPhRk4Aqurq+bNb36zK5JCAAKJCPz93\/+9edaznmVuvPHGJCN86EMfMu9\/\/\/uTxCbofAkgYObLv3B0\/a8PvvjFLxa2NaVya2vL3HDDDUmme\/r0afOqV73K\/OVf\/mWS+Ap66623mn\/\/939XNrqJzde+9jWjdUQPTkAIRCbwN3\/zNybV9egf\/\/EfzWtf+1rzK7\/yK+YOd7hD5JkbI3H0mte8xvzBH\/yBefvb3x49PgHnS6BWAma+KPxG\/\/SnP21+5md+xvzoj\/6oee9732ti34QU753vfKd56lOfaj73uc+ZFP9pDU972tPM4cOHzXOe85yoF6dbbrnF\/PZv\/7Z5xCMeYR75yEeaV7\/61VGXID4SLx\/72MfMd3zHd0SNnQ22uLg4\/EQosZGtj5HXRfs3f\/M3zQ\/+4A+apz\/96Ub7ESNu22L81V\/9lfmnf\/qnJMty79MrrrjC3Pe+901yc8uOcfDgQfPBD34wyVoU9NSpU8M1fOUrX1ExiulnTXH3799vfu3Xfs288pWvjHqt0CTvc5\/7mOXlZfOWt7wl+rV0e3vbfPzjHzcvfelLh9ckCTFEjKi3x3a1ZynpV6I3\/y\/+4i+aK6+80jz84Q83f\/7nf25i3+AWFhaMxMXjH\/948xM\/8RPRRYzE0S\/90i+ZH\/\/xHzd\/9md\/Zs4\/\/3zzfd\/3febd7353FIB\/9Ed\/ZL70pS+Z973vfUZHt095ylOixFUQXVAlXnRR+vVf\/\/Ukn9g0juySSy4xshSfPCXuNP83vOEN5jd+4zfMn\/7pnxp9StT6NHYM083zHe94x\/D9qbi6eGtfYsQuiqEx\/vZv\/9bEvIFeeOGF5hnPeEYSESMB\/MlPftJ89KMfNS95yUuMBOUXvvCFoqUF12kMnaZqnOc\/\/\/nDMTY2NoLjjesokfH7v\/\/75j\/\/8z\/NpZdeOs6tdP2nPvUpc9VVV5m73\/3uRntx7bXXmjvd6U6l40zqcPvb3374Ieqzn\/2sed3rXhdVxOzZs2d4DdXJjuxFL3qR0c+BruOT5tTQtk5OGwHjue16PvsXf\/EX5sUvfrGRuNAJyctf\/nKjT+r6voRuGJ6hCt30aUE3ATUuLKQRMRJbr3\/9681zn\/tco0+E+mT1q7\/6q8NPV8+3F9iqJwF6LKIjW910dGHavXv3UMyIk24QVcWAjoEltF74whcOxYsu3Dp+TvHJdmFhwXzXd32XOX78uKm6t9rTcSaRJPZaiz6FjvMrW68\/G695v+AFLzAve9nLzCc+8Qmzd+\/esmG8\/PW+\/cM\/\/MOhGNB6vDpNcdLPwwc+8IGhmH\/mM58ZXcTcfPPNZjAYGL1H9WFEpwD\/8R\/\/MWVW5Zr1CPXkyZPDTg960IOGY1199dVRT271vpF40SA6zdu1a5eJJSTvda97DQXRE57whOHcJV4UW98Nq\/qzrPk607XiOfYkOIWIcWMoRcSIQrsMAeO5n7rg6aKav0CrTj98b3zjGz0jnesm4fDt3\/7t5n73u5\/5qZ\/6KSOhdOLEieFjJImlWCcxN910k5GtrKzsmMSjHvWo4SmMjux3NJQs6EKkEx19ynnb295mHve4x5nv\/\/7vH46pT+Y6vZKIKhn2rLtOvq6\/\/noj1rr56MKtT7nidtYpYkbH2w94wAPMb\/3Wbxntf8TQO0ItLCyYJz3pSeYjH\/mIiXUKsLCwYB796EcPBbZOw3Rzu93tbrdj3BgFJ17W19eHX8SMNYY+Pet7EZq3BHdsEXP\/+99\/uHy9f\/Qh5Bu\/8RuNxMCwMtI\/GuPyyy8f\/mn4z3\/+80bvp3vc4x5GglV\/+bvqMJqvfgYUR5wkXmIKSf2MaV\/1M3f06FHz7Gc\/2\/zJn\/zJ8HslF198sYa9zSrmdO3QdRQRUxFkx7ojYDw3XJ9o9f+8yH8vRRe\/Jz7xieY973mPcZ+2PEOeddNzeD3SkTi68sorjY6df\/iHf9g85CEPMf\/yL\/9i9MOtC1R+7LMBPDOKoy+n6mg422VhYWE41le\/+tVsdem84uvxlD45i4cek+jb\/xIuP\/\/zP280tgRU6cCjDuKk5\/ASMI997GONLna6GWgPRi7RE4m7Bz7wgUZ7\/Na3vtXolCn6IDag2Gnvxc4WK78kLP74j\/\/Y6H2ruesxSRXxWDQhjaEbpm5y+i2SWOIlP9Z3f\/d3D08NY4oYvWd+53d+Z\/i+z46nNUl867Fetj4kr5\/nn\/u5nxueFn7Lt3zL8IuqEgJ6z+oko+p+6OdJfwFW1wYnXmLvxcMe9jCjU1uxkpAXB13nxEn5mKafgbyIkUjTdS\/meJzExNy1+cZCwHjyv+Md72h0IX3FK15hip5j62J13nnneUbb6bawsDD8TsqTn\/xk83u\/93vD0xBd4PRoRN8h0SmALrg6kt7Zs1xJP7iPecxjjJ4F54+A9SlLF5ByEc\/1vutd7zr8lKZn5zqC1hG9vD784Q8bfcoVJ5VDzYkYXUT1aVaf1ENj+fRbWFgYfllY31dZWloyehz2Iz\/yIyYvAn1iTfPRevRJfZqfT7s+Pd\/tbncbfmrWSZhEjB4p+fT19XFjpBQvbi762XMnMddee62rdmlQqvfmwsLC2b6f+cxnzF\/\/9V8b7fV3fud3nq2PkRF79zOnn2M9zrvgggsqhZZg1LUhlXhR\/G\/7tm8z3\/RN32Tufe97m3\/91381v\/u7vzs82XvXu95Vae7jOusa5ESMvk+nEyZ9l0tibVyfkHpdC\/XFZH0PUF+qD4lBn\/kTQMCU2AP95pH+PxVKdQPTpwKdlugHTTeIhYXbLoYlwg5dFxbOiBg9b\/7Jn\/xJo4upHsfo2fkv\/\/IvD39l+Ju\/+ZuHvlX+UfwHP\/jBRjdhnY7owqofYK3hyJEjVULv6KtHLvqkqS\/d6vsviq9Po7oo7nAMKEjE6EL6pje9afjrkdqHgDClumje+q6EHmvoZEPirFQAD2fd0PRIUuLMw32ii+arm4\/ShYWF4eOLquIxP6BiuzHybSnKEjG6od35zneOHl5fVNVJg76Yr\/erBEbMQfT9mh\/4gR8wOtHQF7Z\/9md\/dng6FmOM1EJS4uGe97zn8LcWxUfiTh+EYsy9KIYTMboGql0nTBKbyscynexovx\/60IcanbDGikuc2RJAwJTgrQu2vvT6vd\/7vUaPePQJV2JDFyM97y4RqtB1YeFcEVPoWKHSrUFz1icQPZfXrxnqEYPyFULv6KqLkD756zdf9JsRetSgLw3vcKpQkIhxj5P02wsVQlXvGinCN3zDNxh96VbCNVLI1oWRcIwtxATpW7\/1W41ipxAviq\/YOrXQF2D1CDTmz4J+plMKScXXo1Rd6y677LLhd3piCwoxypquH7o+6RcCUoylR9k6VUohjrLrIJ+WAAKmJF\/9MOvXnHVqodMXHW\/qOXTJMGPdFxZuEzHPe97zkvwxOF0Qvud7vmf42wr6Y236JKLHF2MnFdigEyOdWPzYj\/2YueiiiwKjjO8mEaMvQ+qLzuO9aIHAdAIS7zrVi33ykh1ZwlTxdQ3J1jclr3nrupH6sa3joevUwkL4qbaLU5TqEZJEn8YoaqeuGQQQMDXcp4WFMyJGJwseN\/4armB2U9INQd8Pmt2IjAQBCEAAAnUggICpwy4UzGFhYcGEfim4IBxVEIAABCAAgVYR2FV5NQSAAAQgAAEIQAACMyaAgJkxcIaDAAQgAAEIiABWjQACpho\/ekMAAhCAAAQgMAcCCJg5QGdICIQS0J+mz\/ctqsv7hJanxVZ7lpgJDAAAAkJJREFUGQudB\/1SECAmBJpNAAHT7P1j9h0joF\/dl2AIWbb6ZS0fI9vm8vJx+XyqNpnm5GPyxSAAAQjEIoCAiUWSOBCYEQGJBTeURIXySvOmemdqc\/2UylQncz6qc6Y6l3dpvk5lZ4ozzpxPPqUMAQhAoAoBBEwVevSFwBwJSDD4igv55adaVJf3mVZ2MZTmTX1Vp1SWzauMQQACEKhCAAFThR59G0yg+VMfJwicsPFZoWLI38e3jI9iKnaZPvhCAAIQKEMAAVOGFr4QqAEBiYNJ08gKB\/lmy5P6ZdvUR31dnfKqc+VJaRnfSXFogwAEIDCJAAJmEp2EbYSGQCwCTjAonRRT7b4iZFKcbJti5k3t+TpXVhsGAQhAIAYBBEwMisSAwIwISAjEFiHjpq5xNJ5M+SI\/1edNfvk6V1YbBgEIQKACgbNdETBnUZCBQPMIZMWFRILKZVYhf\/Ur0wdfCEAAAnUggICpwy4wBwh4EMiLjXxZISRGVK+8zJVVp7zqnBXVZdtcu\/opL3PtpBDoLAEWXhsCCJjabAUTgcBkAhISzkNiIlt29UpVr3blZSrLlJepTZaty9a7tmy78jK1OVOfrI2rz\/qQhwAEIBCLAAImFkniQGCGBCQmJg03qV1tsnx\/1TnLt7mya1fq6lyqOmeujjQ6AQJCAAIjAgiYEQgSCEAAAhCAAASaQwAB05y9YqYQmD8BZgABCECgJgQQMDXZCKYBAQhAAAIQgIA\/AQSMPys850+AGUAAAhCAAASGBP4\/AAAA\/\/\/daXDwAAAABklEQVQDAC\/LyQzAR42LAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:5e7d38d5]
%   data: {"dataType":"text","outputData":{"text":"[12:36:00][INFO]  --- R05 | Section 4: Generate with Markov Model and Evaluate  [Research L4] ---\n","truncated":false}}
%---
%[output:43b65124]
%   data: {"dataType":"text","outputData":{"text":"[12:36:00][INFO]  バイグラムマルコフモデルで300 SMILESを生成中 ...\n","truncated":false}}
%---
%[output:755247d8]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   0% (  1\/300) 生成中 (Markov)\r[----------]   1% (  2\/300) 生成中 (Markov)\r[----------]   1% (  3\/300) 生成中 (Markov)\r[----------]   1% (  4\/300) 生成中 (Markov)\r[----------]   2% (  5\/300) 生成中 (Markov)\r[----------]   2% (  6\/300) 生成中 (Markov)\r[----------]   2% (  7\/300) 生成中 (Markov)\r[----------]   3% (  8\/300) 生成中 (Markov)\r[----------]   3% (  9\/300) 生成中 (Markov)\r[----------]   3% ( 10\/300) 生成中 (Markov)\r[----------]   4% ( 11\/300) 生成中 (Markov)\r[----------]   4% ( 12\/300) 生成中 (Markov)\r[----------]   4% ( 13\/300) 生成中 (Markov)\r[----------]   5% ( 14\/300) 生成中 (Markov)\r[#---------]   5% ( 15\/300) 生成中 (Markov)\r[#---------]   5% ( 16\/300) 生成中 (Markov)\r[#---------]   6% ( 17\/300) 生成中 (Markov)\r[#---------]   6% ( 18\/300) 生成中 (Markov)\r[#---------]   6% ( 19\/300) 生成中 (Markov)\r[#---------]   7% ( 20\/300) 生成中 (Markov)\r[#---------]   7% ( 21\/300) 生成中 (Markov)\r[#---------]   7% ( 22\/300) 生成中 (Markov)\r[#---------]   8% ( 23\/300) 生成中 (Markov)\r[#---------]   8% ( 24\/300) 生成中 (Markov)\r[#---------]   8% ( 25\/300) 生成中 (Markov)\r[#---------]   9% ( 26\/300) 生成中 (Markov)\r[#---------]   9% ( 27\/300) 生成中 (Markov)\r[#---------]   9% ( 28\/300) 生成中 (Markov)\r[#---------]  10% ( 29\/300) 生成中 (Markov)\r[#---------]  10% ( 30\/300) 生成中 (Markov)\r[#---------]  10% ( 31\/300) 生成中 (Markov)\r[#---------]  11% ( 32\/300) 生成中 (Markov)\r[#---------]  11% ( 33\/300) 生成中 (Markov)\r[#---------]  11% ( 34\/300) 生成中 (Markov)\r[#---------]  12% ( 35\/300) 生成中 (Markov)\r[#---------]  12% ( 36\/300) 生成中 (Markov)\r[#---------]  12% ( 37\/300) 生成中 (Markov)\r[#---------]  13% ( 38\/300) 生成中 (Markov)\r[#---------]  13% ( 39\/300) 生成中 (Markov)\r[#---------]  13% ( 40\/300) 生成中 (Markov)\r[#---------]  14% ( 41\/300) 生成中 (Markov)\r[#---------]  14% ( 42\/300) 生成中 (Markov)\r[#---------]  14% ( 43\/300) 生成中 (Markov)\r[#---------]  15% ( 44\/300) 生成中 (Markov)\r[##--------]  15% ( 45\/300) 生成中 (Markov)\r[##--------]  15% ( 46\/300) 生成中 (Markov)\r[##--------]  16% ( 47\/300) 生成中 (Markov)\r[##--------]  16% ( 48\/300) 生成中 (Markov)\r[##--------]  16% ( 49\/300) 生成中 (Markov)\r[##--------]  17% ( 50\/300) 生成中 (Markov)\r[##--------]  17% ( 51\/300) 生成中 (Markov)\r[##--------]  17% ( 52\/300) 生成中 (Markov)\r[##--------]  18% ( 53\/300) 生成中 (Markov)\r[##--------]  18% ( 54\/300) 生成中 (Markov)\r[##--------]  18% ( 55\/300) 生成中 (Markov)\r[##--------]  19% ( 56\/300) 生成中 (Markov)\r[##--------]  19% ( 57\/300) 生成中 (Markov)\r[##--------]  19% ( 58\/300) 生成中 (Markov)\r[##--------]  20% ( 59\/300) 生成中 (Markov)\r[##--------]  20% ( 60\/300) 生成中 (Markov)\r[##--------]  20% ( 61\/300) 生成中 (Markov)\r[##--------]  21% ( 62\/300) 生成中 (Markov)\r[##--------]  21% ( 63\/300) 生成中 (Markov)\r[##--------]  21% ( 64\/300) 生成中 (Markov)\r[##--------]  22% ( 65\/300) 生成中 (Markov)\r[##--------]  22% ( 66\/300) 生成中 (Markov)\r[##--------]  22% ( 67\/300) 生成中 (Markov)\r[##--------]  23% ( 68\/300) 生成中 (Markov)\r[##--------]  23% ( 69\/300) 生成中 (Markov)\r[##--------]  23% ( 70\/300) 生成中 (Markov)\r[##--------]  24% ( 71\/300) 生成中 (Markov)\r[##--------]  24% ( 72\/300) 生成中 (Markov)\r[##--------]  24% ( 73\/300) 生成中 (Markov)\r[##--------]  25% ( 74\/300) 生成中 (Markov)\r[###-------]  25% ( 75\/300) 生成中 (Markov)\r[###-------]  25% ( 76\/300) 生成中 (Markov)\r[###-------]  26% ( 77\/300) 生成中 (Markov)\r[###-------]  26% ( 78\/300) 生成中 (Markov)\r[###-------]  26% ( 79\/300) 生成中 (Markov)\r[###-------]  27% ( 80\/300) 生成中 (Markov)\r[###-------]  27% ( 81\/300) 生成中 (Markov)\r[###-------]  27% ( 82\/300) 生成中 (Markov)\r[###-------]  28% ( 83\/300) 生成中 (Markov)\r[###-------]  28% ( 84\/300) 生成中 (Markov)\r[###-------]  28% ( 85\/300) 生成中 (Markov)\r[###-------]  29% ( 86\/300) 生成中 (Markov)\r[###-------]  29% ( 87\/300) 生成中 (Markov)\r[###-------]  29% ( 88\/300) 生成中 (Markov)\r[###-------]  30% ( 89\/300) 生成中 (Markov)\r[###-------]  30% ( 90\/300) 生成中 (Markov)\r[###-------]  30% ( 91\/300) 生成中 (Markov)\r[###-------]  31% ( 92\/300) 生成中 (Markov)\r[###-------]  31% ( 93\/300) 生成中 (Markov)\r[###-------]  31% ( 94\/300) 生成中 (Markov)\r[###-------]  32% ( 95\/300) 生成中 (Markov)\r[###-------]  32% ( 96\/300) 生成中 (Markov)\r[###-------]  32% ( 97\/300) 生成中 (Markov)\r[###-------]  33% ( 98\/300) 生成中 (Markov)\r[###-------]  33% ( 99\/300) 生成中 (Markov)\r[###-------]  33% (100\/300) 生成中 (Markov)\r[###-------]  34% (101\/300) 生成中 (Markov)\r[###-------]  34% (102\/300) 生成中 (Markov)\r[###-------]  34% (103\/300) 生成中 (Markov)\r[###-------]  35% (104\/300) 生成中 (Markov)\r[####------]  35% (105\/300) 生成中 (Markov)\r[####------]  35% (106\/300) 生成中 (Markov)\r[####------]  36% (107\/300) 生成中 (Markov)\r[####------]  36% (108\/300) 生成中 (Markov)\r[####------]  36% (109\/300) 生成中 (Markov)\r[####------]  37% (110\/300) 生成中 (Markov)\r[####------]  37% (111\/300) 生成中 (Markov)\r[####------]  37% (112\/300) 生成中 (Markov)\r[####------]  38% (113\/300) 生成中 (Markov)\r[####------]  38% (114\/300) 生成中 (Markov)\r[####------]  38% (115\/300) 生成中 (Markov)\r[####------]  39% (116\/300) 生成中 (Markov)\r[####------]  39% (117\/300) 生成中 (Markov)\r[####------]  39% (118\/300) 生成中 (Markov)\r[####------]  40% (119\/300) 生成中 (Markov)\r[####------]  40% (120\/300) 生成中 (Markov)\r[####------]  40% (121\/300) 生成中 (Markov)\r[####------]  41% (122\/300) 生成中 (Markov)\r[####------]  41% (123\/300) 生成中 (Markov)\r[####------]  41% (124\/300) 生成中 (Markov)\r[####------]  42% (125\/300) 生成中 (Markov)\r[####------]  42% (126\/300) 生成中 (Markov)\r[####------]  42% (127\/300) 生成中 (Markov)\r[####------]  43% (128\/300) 生成中 (Markov)\r[####------]  43% (129\/300) 生成中 (Markov)\r[####------]  43% (130\/300) 生成中 (Markov)\r[####------]  44% (131\/300) 生成中 (Markov)\r[####------]  44% (132\/300) 生成中 (Markov)\r[####------]  44% (133\/300) 生成中 (Markov)\r[####------]  45% (134\/300) 生成中 (Markov)\r[#####-----]  45% (135\/300) 生成中 (Markov)\r[#####-----]  45% (136\/300) 生成中 (Markov)\r[#####-----]  46% (137\/300) 生成中 (Markov)\r[#####-----]  46% (138\/300) 生成中 (Markov)\r[#####-----]  46% (139\/300) 生成中 (Markov)\r[#####-----]  47% (140\/300) 生成中 (Markov)\r[#####-----]  47% (141\/300) 生成中 (Markov)\r[#####-----]  47% (142\/300) 生成中 (Markov)\r[#####-----]  48% (143\/300) 生成中 (Markov)\r[#####-----]  48% (144\/300) 生成中 (Markov)\r[#####-----]  48% (145\/300) 生成中 (Markov)\r[#####-----]  49% (146\/300) 生成中 (Markov)\r[#####-----]  49% (147\/300) 生成中 (Markov)\r[#####-----]  49% (148\/300) 生成中 (Markov)\r[#####-----]  50% (149\/300) 生成中 (Markov)\r[#####-----]  50% (150\/300) 生成中 (Markov)\r[#####-----]  50% (151\/300) 生成中 (Markov)\r[#####-----]  51% (152\/300) 生成中 (Markov)\r[#####-----]  51% (153\/300) 生成中 (Markov)\r[#####-----]  51% (154\/300) 生成中 (Markov)\r[#####-----]  52% (155\/300) 生成中 (Markov)\r[#####-----]  52% (156\/300) 生成中 (Markov)\r[#####-----]  52% (157\/300) 生成中 (Markov)\r[#####-----]  53% (158\/300) 生成中 (Markov)\r[#####-----]  53% (159\/300) 生成中 (Markov)\r[#####-----]  53% (160\/300) 生成中 (Markov)\r[#####-----]  54% (161\/300) 生成中 (Markov)\r[#####-----]  54% (162\/300) 生成中 (Markov)\r[#####-----]  54% (163\/300) 生成中 (Markov)\r[#####-----]  55% (164\/300) 生成中 (Markov)\r[######----]  55% (165\/300) 生成中 (Markov)\r[######----]  55% (166\/300) 生成中 (Markov)\r[######----]  56% (167\/300) 生成中 (Markov)\r[######----]  56% (168\/300) 生成中 (Markov)\r[######----]  56% (169\/300) 生成中 (Markov)\r[######----]  57% (170\/300) 生成中 (Markov)\r[######----]  57% (171\/300) 生成中 (Markov)\r[######----]  57% (172\/300) 生成中 (Markov)\r[######----]  58% (173\/300) 生成中 (Markov)\r[######----]  58% (174\/300) 生成中 (Markov)\r[######----]  58% (175\/300) 生成中 (Markov)\r[######----]  59% (176\/300) 生成中 (Markov)\r[######----]  59% (177\/300) 生成中 (Markov)\r[######----]  59% (178\/300) 生成中 (Markov)\r[######----]  60% (179\/300) 生成中 (Markov)\r[######----]  60% (180\/300) 生成中 (Markov)\r[######----]  60% (181\/300) 生成中 (Markov)\r[######----]  61% (182\/300) 生成中 (Markov)\r[######----]  61% (183\/300) 生成中 (Markov)\r[######----]  61% (184\/300) 生成中 (Markov)\r[######----]  62% (185\/300) 生成中 (Markov)\r[######----]  62% (186\/300) 生成中 (Markov)\r[######----]  62% (187\/300) 生成中 (Markov)\r[######----]  63% (188\/300) 生成中 (Markov)\r[######----]  63% (189\/300) 生成中 (Markov)\r[######----]  63% (190\/300) 生成中 (Markov)\r[######----]  64% (191\/300) 生成中 (Markov)\r[######----]  64% (192\/300) 生成中 (Markov)\r[######----]  64% (193\/300) 生成中 (Markov)\r[######----]  65% (194\/300) 生成中 (Markov)\r[#######---]  65% (195\/300) 生成中 (Markov)\r[#######---]  65% (196\/300) 生成中 (Markov)\r[#######---]  66% (197\/300) 生成中 (Markov)\r[#######---]  66% (198\/300) 生成中 (Markov)\r[#######---]  66% (199\/300) 生成中 (Markov)\r[#######---]  67% (200\/300) 生成中 (Markov)\r[#######---]  67% (201\/300) 生成中 (Markov)\r[#######---]  67% (202\/300) 生成中 (Markov)\r[#######---]  68% (203\/300) 生成中 (Markov)\r[#######---]  68% (204\/300) 生成中 (Markov)\r[#######---]  68% (205\/300) 生成中 (Markov)\r[#######---]  69% (206\/300) 生成中 (Markov)\r[#######---]  69% (207\/300) 生成中 (Markov)\r[#######---]  69% (208\/300) 生成中 (Markov)\r[#######---]  70% (209\/300) 生成中 (Markov)\r[#######---]  70% (210\/300) 生成中 (Markov)\r[#######---]  70% (211\/300) 生成中 (Markov)\r[#######---]  71% (212\/300) 生成中 (Markov)\r[#######---]  71% (213\/300) 生成中 (Markov)\r[#######---]  71% (214\/300) 生成中 (Markov)\r[#######---]  72% (215\/300) 生成中 (Markov)\r[#######---]  72% (216\/300) 生成中 (Markov)\r[#######---]  72% (217\/300) 生成中 (Markov)\r[#######---]  73% (218\/300) 生成中 (Markov)\r[#######---]  73% (219\/300) 生成中 (Markov)\r[#######---]  73% (220\/300) 生成中 (Markov)\r[#######---]  74% (221\/300) 生成中 (Markov)\r[#######---]  74% (222\/300) 生成中 (Markov)\r[#######---]  74% (223\/300) 生成中 (Markov)\r[#######---]  75% (224\/300) 生成中 (Markov)\r[########--]  75% (225\/300) 生成中 (Markov)\r[########--]  75% (226\/300) 生成中 (Markov)\r[########--]  76% (227\/300) 生成中 (Markov)\r[########--]  76% (228\/300) 生成中 (Markov)\r[########--]  76% (229\/300) 生成中 (Markov)\r[########--]  77% (230\/300) 生成中 (Markov)\r[########--]  77% (231\/300) 生成中 (Markov)\r[########--]  77% (232\/300) 生成中 (Markov)\r[########--]  78% (233\/300) 生成中 (Markov)\r[########--]  78% (234\/300) 生成中 (Markov)\r[########--]  78% (235\/300) 生成中 (Markov)\r[########--]  79% (236\/300) 生成中 (Markov)\r[########--]  79% (237\/300) 生成中 (Markov)\r[########--]  79% (238\/300) 生成中 (Markov)\r[########--]  80% (239\/300) 生成中 (Markov)\r[########--]  80% (240\/300) 生成中 (Markov)\r[########--]  80% (241\/300) 生成中 (Markov)\r[########--]  81% (242\/300) 生成中 (Markov)\r[########--]  81% (243\/300) 生成中 (Markov)\r[########--]  81% (244\/300) 生成中 (Markov)\r[########--]  82% (245\/300) 生成中 (Markov)\r[########--]  82% (246\/300) 生成中 (Markov)\r[########--]  82% (247\/300) 生成中 (Markov)\r[########--]  83% (248\/300) 生成中 (Markov)\r[########--]  83% (249\/300) 生成中 (Markov)\r[########--]  83% (250\/300) 生成中 (Markov)\r[########--]  84% (251\/300) 生成中 (Markov)\r[########--]  84% (252\/300) 生成中 (Markov)\r[########--]  84% (253\/300) 生成中 (Markov)\r[########--]  85% (254\/300) 生成中 (Markov)\r[#########-]  85% (255\/300) 生成中 (Markov)\r[#########-]  85% (256\/300) 生成中 (Markov)\r[#########-]  86% (257\/300) 生成中 (Markov)\r[#########-]  86% (258\/300) 生成中 (Markov)\r[#########-]  86% (259\/300) 生成中 (Markov)\r[#########-]  87% (260\/300) 生成中 (Markov)\r[#########-]  87% (261\/300) 生成中 (Markov)\r[#########-]  87% (262\/300) 生成中 (Markov)\r[#########-]  88% (263\/300) 生成中 (Markov)\r[#########-]  88% (264\/300) 生成中 (Markov)\r[#########-]  88% (265\/300) 生成中 (Markov)\r[#########-]  89% (266\/300) 生成中 (Markov)\r[#########-]  89% (267\/300) 生成中 (Markov)\r[#########-]  89% (268\/300) 生成中 (Markov)\r[#########-]  90% (269\/300) 生成中 (Markov)\r[#########-]  90% (270\/300) 生成中 (Markov)\r[#########-]  90% (271\/300) 生成中 (Markov)\r[#########-]  91% (272\/300) 生成中 (Markov)\r[#########-]  91% (273\/300) 生成中 (Markov)\r[#########-]  91% (274\/300) 生成中 (Markov)\r[#########-]  92% (275\/300) 生成中 (Markov)\r[#########-]  92% (276\/300) 生成中 (Markov)\r[#########-]  92% (277\/300) 生成中 (Markov)\r[#########-]  93% (278\/300) 生成中 (Markov)\r[#########-]  93% (279\/300) 生成中 (Markov)\r[#########-]  93% (280\/300) 生成中 (Markov)\r[#########-]  94% (281\/300) 生成中 (Markov)\r[#########-]  94% (282\/300) 生成中 (Markov)\r[#########-]  94% (283\/300) 生成中 (Markov)\r[#########-]  95% (284\/300) 生成中 (Markov)\r[##########]  95% (285\/300) 生成中 (Markov)\r[##########]  95% (286\/300) 生成中 (Markov)\r[##########]  96% (287\/300) 生成中 (Markov)\r[##########]  96% (288\/300) 生成中 (Markov)\r[##########]  96% (289\/300) 生成中 (Markov)\r[##########]  97% (290\/300) 生成中 (Markov)\r[##########]  97% (291\/300) 生成中 (Markov)\r[##########]  97% (292\/300) 生成中 (Markov)\r[##########]  98% (293\/300) 生成中 (Markov)\r[##########]  98% (294\/300) 生成中 (Markov)\r[##########]  98% (295\/300) 生成中 (Markov)\r[##########]  99% (296\/300) 生成中 (Markov)\r[##########]  99% (297\/300) 生成中 (Markov)\r[##########]  99% (298\/300) 生成中 (Markov)\r[##########] 100% (299\/300) 生成中 (Markov)\r[##########] 100% (300\/300) 生成中 (Markov)\n","truncated":false}}
%---
%[output:5a1e9f82]
%   data: {"dataType":"text","outputData":{"text":"[12:36:01][INFO]  Markov SMILESをRDKitで検証中 ...\n","truncated":false}}
%---
%[output:44621eb7]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   0% (  1\/300) 検証中 (Markov)\r[----------]   1% (  2\/300) 検証中 (Markov)\r[----------]   1% (  3\/300) 検証中 (Markov)\r[----------]   1% (  4\/300) 検証中 (Markov)\r[----------]   2% (  5\/300) 検証中 (Markov)\r[----------]   2% (  6\/300) 検証中 (Markov)\r[----------]   2% (  7\/300) 検証中 (Markov)\r[----------]   3% (  8\/300) 検証中 (Markov)\r[----------]   3% (  9\/300) 検証中 (Markov)\r[----------]   3% ( 10\/300) 検証中 (Markov)\r[----------]   4% ( 11\/300) 検証中 (Markov)\r[----------]   4% ( 12\/300) 検証中 (Markov)\r[----------]   4% ( 13\/300) 検証中 (Markov)\r[----------]   5% ( 14\/300) 検証中 (Markov)\r[#---------]   5% ( 15\/300) 検証中 (Markov)\r[#---------]   5% ( 16\/300) 検証中 (Markov)\r[#---------]   6% ( 17\/300) 検証中 (Markov)\r[#---------]   6% ( 18\/300) 検証中 (Markov)\r[#---------]   6% ( 19\/300) 検証中 (Markov)\r[#---------]   7% ( 20\/300) 検証中 (Markov)\r[#---------]   7% ( 21\/300) 検証中 (Markov)\r[#---------]   7% ( 22\/300) 検証中 (Markov)\r[#---------]   8% ( 23\/300) 検証中 (Markov)\r[#---------]   8% ( 24\/300) 検証中 (Markov)\r[#---------]   8% ( 25\/300) 検証中 (Markov)\r[#---------]   9% ( 26\/300) 検証中 (Markov)\r[#---------]   9% ( 27\/300) 検証中 (Markov)\r[#---------]   9% ( 28\/300) 検証中 (Markov)\r[#---------]  10% ( 29\/300) 検証中 (Markov)\r[#---------]  10% ( 30\/300) 検証中 (Markov)\r[#---------]  10% ( 31\/300) 検証中 (Markov)\r[#---------]  11% ( 32\/300) 検証中 (Markov)\r[#---------]  11% ( 33\/300) 検証中 (Markov)\r[#---------]  11% ( 34\/300) 検証中 (Markov)\r[#---------]  12% ( 35\/300) 検証中 (Markov)\r[#---------]  12% ( 36\/300) 検証中 (Markov)\r[#---------]  12% ( 37\/300) 検証中 (Markov)\r[#---------]  13% ( 38\/300) 検証中 (Markov)\r[#---------]  13% ( 39\/300) 検証中 (Markov)\r[#---------]  13% ( 40\/300) 検証中 (Markov)\r[#---------]  14% ( 41\/300) 検証中 (Markov)\r[#---------]  14% ( 42\/300) 検証中 (Markov)\r[#---------]  14% ( 43\/300) 検証中 (Markov)\r[#---------]  15% ( 44\/300) 検証中 (Markov)\r[##--------]  15% ( 45\/300) 検証中 (Markov)\r[##--------]  15% ( 46\/300) 検証中 (Markov)\r[##--------]  16% ( 47\/300) 検証中 (Markov)\r[##--------]  16% ( 48\/300) 検証中 (Markov)\r[##--------]  16% ( 49\/300) 検証中 (Markov)\r[##--------]  17% ( 50\/300) 検証中 (Markov)\r[##--------]  17% ( 51\/300) 検証中 (Markov)\r[##--------]  17% ( 52\/300) 検証中 (Markov)\r[##--------]  18% ( 53\/300) 検証中 (Markov)\r[##--------]  18% ( 54\/300) 検証中 (Markov)\r[##--------]  18% ( 55\/300) 検証中 (Markov)\r[##--------]  19% ( 56\/300) 検証中 (Markov)\r[##--------]  19% ( 57\/300) 検証中 (Markov)\r[##--------]  19% ( 58\/300) 検証中 (Markov)\r[##--------]  20% ( 59\/300) 検証中 (Markov)\r[##--------]  20% ( 60\/300) 検証中 (Markov)\r[##--------]  20% ( 61\/300) 検証中 (Markov)\r[##--------]  21% ( 62\/300) 検証中 (Markov)\r[##--------]  21% ( 63\/300) 検証中 (Markov)\r[##--------]  21% ( 64\/300) 検証中 (Markov)\r[##--------]  22% ( 65\/300) 検証中 (Markov)\r[##--------]  22% ( 66\/300) 検証中 (Markov)\r[##--------]  22% ( 67\/300) 検証中 (Markov)\r[##--------]  23% ( 68\/300) 検証中 (Markov)\r[##--------]  23% ( 69\/300) 検証中 (Markov)\r[##--------]  23% ( 70\/300) 検証中 (Markov)\r[##--------]  24% ( 71\/300) 検証中 (Markov)\r[##--------]  24% ( 72\/300) 検証中 (Markov)\r[##--------]  24% ( 73\/300) 検証中 (Markov)\r[##--------]  25% ( 74\/300) 検証中 (Markov)\r[###-------]  25% ( 75\/300) 検証中 (Markov)\r[###-------]  25% ( 76\/300) 検証中 (Markov)\r[###-------]  26% ( 77\/300) 検証中 (Markov)\r[###-------]  26% ( 78\/300) 検証中 (Markov)\r[###-------]  26% ( 79\/300) 検証中 (Markov)\r[###-------]  27% ( 80\/300) 検証中 (Markov)\r[###-------]  27% ( 81\/300) 検証中 (Markov)\r[###-------]  27% ( 82\/300) 検証中 (Markov)\r[###-------]  28% ( 83\/300) 検証中 (Markov)\r[###-------]  28% ( 84\/300) 検証中 (Markov)\r[###-------]  28% ( 85\/300) 検証中 (Markov)\r[###-------]  29% ( 86\/300) 検証中 (Markov)\r[###-------]  29% ( 87\/300) 検証中 (Markov)\r[###-------]  29% ( 88\/300) 検証中 (Markov)\r[###-------]  30% ( 89\/300) 検証中 (Markov)\r[###-------]  30% ( 90\/300) 検証中 (Markov)\r[###-------]  30% ( 91\/300) 検証中 (Markov)\r[###-------]  31% ( 92\/300) 検証中 (Markov)\r[###-------]  31% ( 93\/300) 検証中 (Markov)\r[###-------]  31% ( 94\/300) 検証中 (Markov)\r[###-------]  32% ( 95\/300) 検証中 (Markov)\r[###-------]  32% ( 96\/300) 検証中 (Markov)\r[###-------]  32% ( 97\/300) 検証中 (Markov)\r[###-------]  33% ( 98\/300) 検証中 (Markov)\r[###-------]  33% ( 99\/300) 検証中 (Markov)\r[###-------]  33% (100\/300) 検証中 (Markov)\r[###-------]  34% (101\/300) 検証中 (Markov)\r[###-------]  34% (102\/300) 検証中 (Markov)\r[###-------]  34% (103\/300) 検証中 (Markov)\r[###-------]  35% (104\/300) 検証中 (Markov)\r[####------]  35% (105\/300) 検証中 (Markov)\r[####------]  35% (106\/300) 検証中 (Markov)\r[####------]  36% (107\/300) 検証中 (Markov)\r[####------]  36% (108\/300) 検証中 (Markov)\r[####------]  36% (109\/300) 検証中 (Markov)\r[####------]  37% (110\/300) 検証中 (Markov)\r[####------]  37% (111\/300) 検証中 (Markov)\r[####------]  37% (112\/300) 検証中 (Markov)\r[####------]  38% (113\/300) 検証中 (Markov)\r[####------]  38% (114\/300) 検証中 (Markov)\r[####------]  38% (115\/300) 検証中 (Markov)\r[####------]  39% (116\/300) 検証中 (Markov)\r[####------]  39% (117\/300) 検証中 (Markov)\r[####------]  39% (118\/300) 検証中 (Markov)\r[####------]  40% (119\/300) 検証中 (Markov)\r[####------]  40% (120\/300) 検証中 (Markov)\r[####------]  40% (121\/300) 検証中 (Markov)\r[####------]  41% (122\/300) 検証中 (Markov)\r[####------]  41% (123\/300) 検証中 (Markov)\r[####------]  41% (124\/300) 検証中 (Markov)\r[####------]  42% (125\/300) 検証中 (Markov)\r[####------]  42% (126\/300) 検証中 (Markov)\r[####------]  42% (127\/300) 検証中 (Markov)\r[####------]  43% (128\/300) 検証中 (Markov)\r[####------]  43% (129\/300) 検証中 (Markov)\r[####------]  43% (130\/300) 検証中 (Markov)\r[####------]  44% (131\/300) 検証中 (Markov)\r[####------]  44% (132\/300) 検証中 (Markov)\r[####------]  44% (133\/300) 検証中 (Markov)\r[####------]  45% (134\/300) 検証中 (Markov)\r[#####-----]  45% (135\/300) 検証中 (Markov)\r[#####-----]  45% (136\/300) 検証中 (Markov)\r[#####-----]  46% (137\/300) 検証中 (Markov)\r[#####-----]  46% (138\/300) 検証中 (Markov)\r[#####-----]  46% (139\/300) 検証中 (Markov)\r[#####-----]  47% (140\/300) 検証中 (Markov)\r[#####-----]  47% (141\/300) 検証中 (Markov)\r[#####-----]  47% (142\/300) 検証中 (Markov)\r[#####-----]  48% (143\/300) 検証中 (Markov)\r[#####-----]  48% (144\/300) 検証中 (Markov)\r[#####-----]  48% (145\/300) 検証中 (Markov)\r[#####-----]  49% (146\/300) 検証中 (Markov)\r[#####-----]  49% (147\/300) 検証中 (Markov)\r[#####-----]  49% (148\/300) 検証中 (Markov)\r[#####-----]  50% (149\/300) 検証中 (Markov)\r[#####-----]  50% (150\/300) 検証中 (Markov)\r[#####-----]  50% (151\/300) 検証中 (Markov)\r[#####-----]  51% (152\/300) 検証中 (Markov)\r[#####-----]  51% (153\/300) 検証中 (Markov)\r[#####-----]  51% (154\/300) 検証中 (Markov)\r[#####-----]  52% (155\/300) 検証中 (Markov)\r[#####-----]  52% (156\/300) 検証中 (Markov)\r[#####-----]  52% (157\/300) 検証中 (Markov)\r[#####-----]  53% (158\/300) 検証中 (Markov)\r[#####-----]  53% (159\/300) 検証中 (Markov)\r[#####-----]  53% (160\/300) 検証中 (Markov)\r[#####-----]  54% (161\/300) 検証中 (Markov)\r[#####-----]  54% (162\/300) 検証中 (Markov)\r[#####-----]  54% (163\/300) 検証中 (Markov)\r[#####-----]  55% (164\/300) 検証中 (Markov)\r[######----]  55% (165\/300) 検証中 (Markov)\r[######----]  55% (166\/300) 検証中 (Markov)\r[######----]  56% (167\/300) 検証中 (Markov)\r[######----]  56% (168\/300) 検証中 (Markov)\r[######----]  56% (169\/300) 検証中 (Markov)\r[######----]  57% (170\/300) 検証中 (Markov)\r[######----]  57% (171\/300) 検証中 (Markov)\r[######----]  57% (172\/300) 検証中 (Markov)\r[######----]  58% (173\/300) 検証中 (Markov)\r[######----]  58% (174\/300) 検証中 (Markov)\r[######----]  58% (175\/300) 検証中 (Markov)\r[######----]  59% (176\/300) 検証中 (Markov)\r[######----]  59% (177\/300) 検証中 (Markov)\r[######----]  59% (178\/300) 検証中 (Markov)\r[######----]  60% (179\/300) 検証中 (Markov)\r[######----]  60% (180\/300) 検証中 (Markov)\r[######----]  60% (181\/300) 検証中 (Markov)\r[######----]  61% (182\/300) 検証中 (Markov)\r[######----]  61% (183\/300) 検証中 (Markov)\r[######----]  61% (184\/300) 検証中 (Markov)\r[######----]  62% (185\/300) 検証中 (Markov)\r[######----]  62% (186\/300) 検証中 (Markov)\r[######----]  62% (187\/300) 検証中 (Markov)\r[######----]  63% (188\/300) 検証中 (Markov)\r[######----]  63% (189\/300) 検証中 (Markov)\r[######----]  63% (190\/300) 検証中 (Markov)\r[######----]  64% (191\/300) 検証中 (Markov)\r[######----]  64% (192\/300) 検証中 (Markov)\r[######----]  64% (193\/300) 検証中 (Markov)\r[######----]  65% (194\/300) 検証中 (Markov)\r[#######---]  65% (195\/300) 検証中 (Markov)\r[#######---]  65% (196\/300) 検証中 (Markov)\r[#######---]  66% (197\/300) 検証中 (Markov)\r[#######---]  66% (198\/300) 検証中 (Markov)\r[#######---]  66% (199\/300) 検証中 (Markov)\r[#######---]  67% (200\/300) 検証中 (Markov)\r[#######---]  67% (201\/300) 検証中 (Markov)\r[#######---]  67% (202\/300) 検証中 (Markov)\r[#######---]  68% (203\/300) 検証中 (Markov)\r[#######---]  68% (204\/300) 検証中 (Markov)\r[#######---]  68% (205\/300) 検証中 (Markov)\r[#######---]  69% (206\/300) 検証中 (Markov)\r[#######---]  69% (207\/300) 検証中 (Markov)\r[#######---]  69% (208\/300) 検証中 (Markov)\r[#######---]  70% (209\/300) 検証中 (Markov)\r[#######---]  70% (210\/300) 検証中 (Markov)\r[#######---]  70% (211\/300) 検証中 (Markov)\r[#######---]  71% (212\/300) 検証中 (Markov)\r[#######---]  71% (213\/300) 検証中 (Markov)\r[#######---]  71% (214\/300) 検証中 (Markov)\r[#######---]  72% (215\/300) 検証中 (Markov)\r[#######---]  72% (216\/300) 検証中 (Markov)\r[#######---]  72% (217\/300) 検証中 (Markov)\r[#######---]  73% (218\/300) 検証中 (Markov)\r[#######---]  73% (219\/300) 検証中 (Markov)\r[#######---]  73% (220\/300) 検証中 (Markov)\r[#######---]  74% (221\/300) 検証中 (Markov)\r[#######---]  74% (222\/300) 検証中 (Markov)\r[#######---]  74% (223\/300) 検証中 (Markov)\r[#######---]  75% (224\/300) 検証中 (Markov)\r[########--]  75% (225\/300) 検証中 (Markov)\r[########--]  75% (226\/300) 検証中 (Markov)\r[########--]  76% (227\/300) 検証中 (Markov)\r[########--]  76% (228\/300) 検証中 (Markov)\r[########--]  76% (229\/300) 検証中 (Markov)\r[########--]  77% (230\/300) 検証中 (Markov)\r[########--]  77% (231\/300) 検証中 (Markov)\r[########--]  77% (232\/300) 検証中 (Markov)\r[########--]  78% (233\/300) 検証中 (Markov)\r[########--]  78% (234\/300) 検証中 (Markov)\r[########--]  78% (235\/300) 検証中 (Markov)\r[########--]  79% (236\/300) 検証中 (Markov)\r[########--]  79% (237\/300) 検証中 (Markov)\r[########--]  79% (238\/300) 検証中 (Markov)\r[########--]  80% (239\/300) 検証中 (Markov)\r[########--]  80% (240\/300) 検証中 (Markov)\r[########--]  80% (241\/300) 検証中 (Markov)\r[########--]  81% (242\/300) 検証中 (Markov)\r[########--]  81% (243\/300) 検証中 (Markov)\r[########--]  81% (244\/300) 検証中 (Markov)\r[########--]  82% (245\/300) 検証中 (Markov)\r[########--]  82% (246\/300) 検証中 (Markov)\r[########--]  82% (247\/300) 検証中 (Markov)\r[########--]  83% (248\/300) 検証中 (Markov)\r[########--]  83% (249\/300) 検証中 (Markov)\r[########--]  83% (250\/300) 検証中 (Markov)\r[########--]  84% (251\/300) 検証中 (Markov)\r[########--]  84% (252\/300) 検証中 (Markov)\r[########--]  84% (253\/300) 検証中 (Markov)\r[########--]  85% (254\/300) 検証中 (Markov)\r[#########-]  85% (255\/300) 検証中 (Markov)\r[#########-]  85% (256\/300) 検証中 (Markov)\r[#########-]  86% (257\/300) 検証中 (Markov)\r[#########-]  86% (258\/300) 検証中 (Markov)\r[#########-]  86% (259\/300) 検証中 (Markov)\r[#########-]  87% (260\/300) 検証中 (Markov)\r[#########-]  87% (261\/300) 検証中 (Markov)\r[#########-]  87% (262\/300) 検証中 (Markov)\r[#########-]  88% (263\/300) 検証中 (Markov)\r[#########-]  88% (264\/300) 検証中 (Markov)\r[#########-]  88% (265\/300) 検証中 (Markov)\r[#########-]  89% (266\/300) 検証中 (Markov)\r[#########-]  89% (267\/300) 検証中 (Markov)\r[#########-]  89% (268\/300) 検証中 (Markov)\r[#########-]  90% (269\/300) 検証中 (Markov)\r[#########-]  90% (270\/300) 検証中 (Markov)\r[#########-]  90% (271\/300) 検証中 (Markov)\r[#########-]  91% (272\/300) 検証中 (Markov)\r[#########-]  91% (273\/300) 検証中 (Markov)\r[#########-]  91% (274\/300) 検証中 (Markov)\r[#########-]  92% (275\/300) 検証中 (Markov)\r[#########-]  92% (276\/300) 検証中 (Markov)\r[#########-]  92% (277\/300) 検証中 (Markov)\r[#########-]  93% (278\/300) 検証中 (Markov)\r[#########-]  93% (279\/300) 検証中 (Markov)\r[#########-]  93% (280\/300) 検証中 (Markov)\r[#########-]  94% (281\/300) 検証中 (Markov)\r[#########-]  94% (282\/300) 検証中 (Markov)\r[#########-]  94% (283\/300) 検証中 (Markov)\r[#########-]  95% (284\/300) 検証中 (Markov)\r[##########]  95% (285\/300) 検証中 (Markov)\r[##########]  95% (286\/300) 検証中 (Markov)\r[##########]  96% (287\/300) 検証中 (Markov)\r[##########]  96% (288\/300) 検証中 (Markov)\r[##########]  96% (289\/300) 検証中 (Markov)\r[##########]  97% (290\/300) 検証中 (Markov)\r[##########]  97% (291\/300) 検証中 (Markov)\r[##########]  97% (292\/300) 検証中 (Markov)\r[##########]  98% (293\/300) 検証中 (Markov)\r[##########]  98% (294\/300) 検証中 (Markov)\r[##########]  98% (295\/300) 検証中 (Markov)\r[##########]  99% (296\/300) 検証中 (Markov)\r[##########]  99% (297\/300) 検証中 (Markov)\r[##########]  99% (298\/300) 検証中 (Markov)\r[##########] 100% (299\/300) 検証中 (Markov)\r[##########] 100% (300\/300) 検証中 (Markov)\n","truncated":false}}
%---
%[output:53cbb7d5]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]  === マルコフベースライン結果 (300筆生成) ===\n","truncated":false}}
%---
%[output:4a0ea72c]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]    有効性:   29\/300  (9.7%)\n","truncated":false}}
%---
%[output:0689b894]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]    多様性: 27\/29  (93.1%)\n","truncated":false}}
%---
%[output:16cc4d44]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]    新規性:    27\/29  (93.1%)\n","truncated":false}}
%---
%[output:755e4c19]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]    (本番目標: 有効性>90%  多様性>85%  新規性>60%)\n","truncated":false}}
%---
%[output:9391f3dd]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]  サンプルMarkov SMILES（先頭5筆）:\n","truncated":false}}
%---
%[output:4a69d60d]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]    [ 1] CO\n[12:36:06][INFO]    [ 2] CC(=OC[COCCC)CNCOC@H]1CCCC(C(=C(NC)[CCCCC@H]1CC)CC(=OC)C(C)CCN[C)CCCCCCNC@@H](N3CO)NCCC(=O)[CCC@]3C\n[12:36:06][INFO]    [ 3] CC(C)CCCC(=O)OC[CC@]\n[12:36:06][INFO]    [ 4] CCN(C)N1N(=C(O)C(N=O)C(=C(=O)OCCC)O)CCC(C(=OCC(=O=C(=O)CCC)N(C(CCC(O)C=O)CCCCC1CC)[CCCC@H](N(=))))[\n[12:36:06][INFO]    [ 5] C(OC=C)CC(CC(=O)CC(=O)[CCC@H]1C)CCCCC[CNCC@@H](C(CCCCNC)C(=O)CN=OCCC(=O)C(O)CC(C(=O)NCC(CC[CC])))1\n","truncated":false}}
%---
%[output:0e20cc90]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]  最初の5周の有効Markov SMILES:\n","truncated":false}}
%---
%[output:6f98e3ab]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]    [ 1] CO\n[12:36:06][INFO]    [ 2] CC(=O)O\n[12:36:06][INFO]    [ 3] C(C(=O)N1C(=CC)OC[C@@H](CCO)F)CN1\n[12:36:06][INFO]    [ 4] C(O)CN2CCC(C(N)O)CO2\n[12:36:06][INFO]    [ 5] CCC(O)O\n","truncated":false}}
%---
%[output:1b9fd38c]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]  --- R05 | Section 5: Limits of the Markov Chain -- Motivation for LSTM  [Research L4] ---\n","truncated":false}}
%---
%[output:22588a82]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]  Markov失敗分析 (271無効 \/ 300生成):\n","truncated":false}}
%---
%[output:7db0ce48]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]    括弧不一致 '()':  10 \/ 271  (4%)\n","truncated":false}}
%---
%[output:3ae36f53]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]    角括弧不一致 '[]':     2 \/ 271  (1%)\n","truncated":false}}
%---
%[output:42dfa20a]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]    環閉鎖数字不一致:  11 \/ 271  (4%)\n","truncated":false}}
%---
%[output:125edc24]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]    その他（原子価\/原子\/無効）: 248 \/ 271  (92%)\n","truncated":false}}
%---
%[output:1fb35322]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]  次のステップ: Section 6-8でLSTM文字言語モデルを構築する。\n","truncated":false}}
%---
%[output:05038af6]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]  --- R05 | Section 6: Encode, Pad, and Split  [Research L4] ---\n","truncated":false}}
%---
%[output:779707a9]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]  系列行列: 500 x 99  (語彙=37)\n","truncated":false}}
%---
%[output:956ea17a]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]  分割: 400 訓練 \/ 100 検証\n","truncated":false}}
%---
%[output:747aa858]
%   data: {"dataType":"text","outputData":{"text":"[12:36:06][INFO]  --- R05 | Section 7: Define and Train Character-Level LSTM  [Research L4] ---\n","truncated":false}}
%---
%[output:2bc4d792]
%   data: {"dataType":"text","outputData":{"text":"[12:36:08][INFO]  ネットワーク: Embed(37->16) + LSTM(128) + FC -> softmax  |  パラメータ数: 79621\n","truncated":false}}
%---
%[output:5dba790a]
%   data: {"dataType":"text","outputData":{"text":"[12:36:08][INFO]  訓練トークン対パラメータ比: 4.39  (>1 => 過パラメータ化)\n","truncated":false}}
%---
%[output:1ca68ef1]
%   data: {"dataType":"text","outputData":{"text":"[12:36:11][INFO]  エポック   1\/150  train=3.4883  val=3.1569\n[12:36:16][INFO]  エポック  10\/150  train=2.6523  val=2.6592\n[12:36:20][INFO]  エポック  20\/150  train=2.6141  val=2.6346\n[12:36:25][INFO]  エポック  30\/150  train=2.6089  val=2.6267\n[12:36:30][INFO]  エポック  40\/150  train=2.6055  val=2.6201\n[12:36:34][INFO]  エポック  50\/150  train=2.5971  val=2.6182\n[12:36:39][INFO]  エポック  60\/150  train=2.5970  val=2.6155\n[12:36:44][INFO]  エポック  70\/150  train=2.5932  val=2.6101\n[12:36:49][INFO]  エポック  80\/150  train=2.5960  val=2.6174\n[12:36:54][INFO]  エポック  90\/150  train=2.5968  val=2.6149\n[12:36:59][INFO]  エポック 100\/150  train=2.5947  val=2.6161\n[12:37:03][INFO]  エポック 110\/150  train=2.5913  val=2.6131\n[12:37:08][INFO]  エポック 120\/150  train=2.5963  val=2.6128\n[12:37:12][INFO]  エポック 130\/150  train=2.5929  val=2.6152\n[12:37:17][INFO]  エポック 140\/150  train=2.5956  val=2.6149\n[12:37:21][INFO]  エポック 150\/150  train=2.5966  val=2.6132\n","truncated":false}}
%---
%[output:7e4e2184]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aey9T4hkWX7f+227TFWBHm8Er16poESfLlugWXgpMhd26jbWLLQ0A8ZTGqZvYy3kVW08MEaLjsEjkF9t7IXBRgV9ZrALjGfWfsaGjhYGv9lpJxkP1aepfEyBMNPwBGrhhHr5ubdP5amb98afzMiIGze+Of2955zf73f+fe6JuL+JyKr6a6\/9YwImYAImYAImYAJ7RuCvyT8mYAImYAImYAJrEnD4rgk4gdn1HfD8JmACJmACJmACaxNwArM2MncwARMwgd0T8ApM4NAJOIE59BPg\/ZuACZiACZjAHhJwArOHN81LNoHdE\/AKTMAETGC3BJzA7Ja\/ZzcBEzABEzABE7gCAScwV4DmLrsn4BWYgAmYgAkcNgEnMId9\/717EzABEzABE9hLAk5grnTb3MkETMAETMAETGCXBJzA7JL+FuZ+9OjRwlnwr6NyMPqV7XXquW8uh\/ou8w\/123d7ue+ynvfVZ8NX2ss6vmUq47t12l2V4+Er25uo942ZbblkHupDyn7Kq4hxr9Kvr88mx+obH1vfHKUt13NJn6yubVmbft0YbFfVumOV8WV93fn7+pa2ss7YtLNoW2sS2GC4E5gNwtz1UPlFVZasqWyXdXzoxYsXWkXEXlV53lX6E7sobhU\/MaXyeKWtWycGG+WQlvmH+i2z53EpEfG5zHXaWdi6woeNEpV12gjbuho6G+uOc9141s9aGCeXuU67K3ybEPOWKscs7WW9jLnpOvOuMgdxMMqxtEtle1l2\/WWbehlb1vGVKn3US1+uD9nx40PUs8p2WcdPG1HvCvu6ymPkfiXHbHO5fQJOYLbP\/MZm5EWVxSS5nsuujXZWfoH2lTnmqiVj5jVQv+o4q\/Rj\/DxXWWKnf2nra2PLsdRLDdnLmOvW8\/oYh3ouqXeFr6syBl\/Zpo4NsZeuSnsZi31XymtkftZEm\/oqIp64XFK\/iuif1e2f7WXZjSnbrL9PZcxN1JmTNZZj0y5V+nK96y\/b1HNcWZZzEYOwoRyHrSt8XVtu48sqbUP1bmyOe\/HiRXYNlnmduSSQ\/pTWuAg4gRnX\/dj6avILk7IrFoONEpV12tdRHiuX1xlrV33LN7ibXAPz9KmcE\/86LIkdUndcxh5SN7Zsd+uM0bX1tYlD+PIacxvbdbTOOMQy\/3Xmy33zWIyXha+s0yaOctNinu7YtEv1zdn1l23q3T7YmKtr77N1Y1ZtMwcinhJ167QRvlLYsrDnelnmtVISQ1n6XR8PAScw47kXo1rJpl643XF4M8B2lc2u0i+P343FvuqcxHb708ZejtFtZx+xuU6Z25Sl8C0SsdnPXKWyPZf4cn2TJeMOqTsPcawZdX20Sz8xfcpxxFLvCjv9sp36MuVYytx\/UR\/iShFbtq9VX9L5KusbGrK77jx2jqdNnTKLdla2UWKjRGU9t7EtE7HdNS3r0\/UzRin8ZTvXsaPcziW2PrEu1OezbbwEnMCM995ca2W8YMsXJHVsqwy6TmzfePTvs2\/Lxj4R60DbmnfZPKypVN\/asCHGIpYSYSuFLau0l3X8ZTvXsd+UWDNirr458C1SX59Ftu5YxPbZsGd1\/d02cawfO3VK2tSXiTjiy7g+W+nv1um\/SN3467SZh\/XlMco6NtqIONqIOjZEO4s2vtxeVhJfiviynevY+4R\/2XzElOobBxvjIOpZ9MNGmW0ux0XACcy47sfWV8OLsysW0bXlNr5VRR\/eALrx2PB17ZtuMw\/axlyrrp21ZPX1Yb2o68NWqvSX9rJOTNl+8eJF88va2IfE2ugz5F\/VzhiMtWp8N46+jNG1b6vdnZv2VddE322t+zrzlPujjhatHR8xqDsvNvxde9nGXwpf2c517IgxS\/XZuv48Ri7ps0yMQQx9KK3xEnACM957c+2V8QLkxYio9w2IvSviurbcxrdIi+Za1G9TPubvjsXa++zduLJd9qEv7dK\/qE4sfYihpF3WaSNsq4pxSi3rRyxzUC6LvYqfcRl\/Ud9l\/kV999GXmVAuWz8xY+HDOrrrwYaW7YMYtCxuE37myWK8XM9l10abfZXCtkyMV8bQZoyyzH7sue5y+wScwGyf+WRn5MXMizxvsKw3tuKCj\/jC1FSx4WsaxWXIXoRsvcqatjUpTEotmpd1EUsMJW3qy0Qc8cvibtq\/bB27WGNeE2Xf\/rHndVHS7ovbtI15mK87btdOGw3FdvvfRHto\/nXnYpxuH2x9eyMOO6J+XZXjUEfXHdP9r05g8gkMBxv1IcJeqi9mX215X7zAUG7fxH7y2MyzzvjE03edPjmWfl3hy2N2fdjxryP6MA5lX78hO7H4un2zDTsiblURX2qoHzHMU\/ppYy9tZR0fIq60D9XXiR0aY1U7c60Tu+oeVh2TONaQx80l9qzSn23EYc\/tssSOv7TddJ35UDkP60DYEfXSTx0bPurLRBzxiHoZ32cr\/evUGRsxZhb9qVNuWoyb59v02B7vegQmncDkg\/fV4eslhS+rN2CPjOw3q7un3M5+yu7WsKGufVGb+Dz2orghH32zL4+V27ns2unTpxy\/yJdjKImjLNW1LWuXfbv1bl\/82EphQ9goUblf6tjwl8KWfblOmxjaXWHHj7KPOsKHsr2vJC5rWWxf\/3Vs5fjUmZdyaAz8aFHMUN9FdsZEQ+PiQ0P+7tjEolXju\/277aGxhuy5P37qrANRR9SzjzZ1bNRXFfEoxzMGKm34sHU1ZCcOH6KexZhdZR+xWUM2\/PhyWdaxIWzMQZ2Sdlf4rN0QmHQCsxuku5uVF1jW0Cqyn7Ibgy2r6+trrxPb179rY7w+W5+9Gzeldrlf6qi7P2wo26mj3O4r8aPso45ye1FJXFZfHL4++yZsy8bGjzYxVzkGY6LSVtbxodJW1rs+2qiMuU69byxsqBy3r9215fjSXtazP5eLfDmGkjhEvRS2dZT7ln2yrSyzP9tyO5dD9tLfrec+lNlXltinr3HucNIJDIdsGfacTS+Ls98ETMAETMAETGA8BCadwIA5JyhDyQx2RBzxlgmYgAmYwLgIeDUm0Edg8gkMyQnqS1Cw90Hp2k5PT2WZgc+Az4DPgM\/APp6B7jNtKu1JJzB9SUt545b5ieWwfve739XJyYllBj4DB3kG\/Nr3+99+n4Fvfetbzf8J55k2JU06gdnEjSKB+elPf6qnT5\/q+fPnlhmsdQaePHnSHEOfH792rvr+4TPks3PVs0M\/zg\/PsOaNaGKXSScwfEXEpyyIer53tKljo46oYxvS0dGRjo+PLTNY6wxwbjhTlFc9P+532K87zo7P0GGfgeu8B+TzwxmamiadwHCzSEwQ9ayyTR1l31CZkvT++9KHHw5F2G4CJmACJmACJrAtApNPYDYJcj6X5vNNjrgPY3mN1yHwK7\/yK\/rOd74jyuuM476HS4Cz4zN0uPffOx8m4ARmmM1bnhDaZkpt6asJrEKAh88HH3ywSqhjTKCXgM9QLxYbTUCjT2B8j0zABEzABEzABEygS8AJTJeI2yZgAiZgAiaw\/wQmvwMnMJO\/xd6gCZiACZiACUyPgBOY6d1T78gETMAEdk\/AKzCBGybgBOaGAXt4EzABEzCB9Qnwl4haw\/90w\/pEp9fDCcz07ql3ZAImIJnBHhMgcfE\/4bL4ny+Y6j8PsM6xdQKzBq0Q2uCU2tJXEzABEzCBzRMggeGvv9\/Xf4KjJMJf50+bMmtZm7huDLasKf\/zAOx7VTmBWZWU40xgHQKONQETuDYB\/hr86\/w1+rvqy9\/unsUaAEH5+PHj5p8iye1sIxZfKWJym7hScMF\/6HICc+gnwPs3ARMwARPYKAH+fb2sZQOTvBBLiYjvltisywScwFxmMgWL92ACJmACJrAjAiQgWcuWkJMXyhyb67nMdpdvE3AC8zYPt0zABEzABEzgWgRIPLJWGYjYMo7kh3YuqVuXCdxMAnN5HltMwARMwARM4MoEPvxQGrPKjZF4ZJX2vjpx2HNJPSc0ucRmXSbgBOYyE1tMwARMwARGRiBGKUYpRilGKUYpRilGKUYpRilGKUYpRilGKUYpRilGKUYpRilGKUYpRilGKUYpRilGKUYpRilGKUYpRilGKUYpRilGKUYpRilGKUYpRinGt2GReGS97bncIg5rLklkEDZKRN26TMAJzGUmtpiACZiACYyMwMcfS2NWF1df4tFn6\/ajnZOZXGKzLhNwAnOZyaAlhNaVUlv6agImYALTIjDe3dS1VNdSXUt1LdW1VNdSXUt1LdW1VNdSXUt1LdW1VNdSXUt1LdW1VNdSXUt1LdW1VNdSXUt1LdW1VNdSXUt1LdW1VNdSXUt1LdW1VNdSXUt1LdW1VNdSXUt1fZlbTj4oFyUu2ZfLMh4b7cuj2wKByScw3HzEZoe0zD\/Uz3YTMAETMAET6BIg8SjV5y9txOZ2rnfL7Hd5QWDSCQyJCYcAUb\/Y9kVtyH4R4ZoJmMC2CHgeEzABE1iVwKQTmFUhOM4ETMAETMAETGC\/CEw6geGTl\/26HV7tbgl4dhMwARPYDIG+T\/eHbNgRM1N2hd26TGDSCQzbzQehL5nB12enn2UCJmACJmACmyKQnzeU5Zg8g7KwD9XxWW8TmHwCkw9D99C8jWF5i38dNYQ27mc\/O9PZ2eblMc3UZ8BnwGfgrH2j3eNrft6UJc8i2rnM28OWlW2rlkNnhedV1qpj7WPcpBMYDsWym5JjcjkUz78K+uMf\/6Rx\/9mf\/ZlevnxpmcHSM8CbyKtXr5bG+Tz59TR0Bg7xDPGaad5s9\/RCksLSc0k9P2NyiQ0Rk0V7Hf385z\/vfW959uyZTk5OGvHsWmfMfYotEph9WvZm1loeGuqLRn369KmOj4+akF\/\/9V\/XgwcPLDNYegbu37+ve\/fuLY3zefLraegMHOIZ+trXvta81751iVGKUYpRilGKUYpRilGK8a3QS40YpRilGKUYpRilGKUYpRilGC91uWSIUYpRilGKUYpRilGKUYrxrfCcpOQSZ37G5BIbIiYrtylRaafd1dB7S13Xev78eaMnT550u02mPekEhoOSDwD1fNew5fqq5dHRkR4+fNiE37p1S3fu3LHMYOkZuHv3rm7fvr00zufJr6ehM3CoZ0jdn2X\/EFI3vmwv64u\/jO+rEzMk7D19+p473ecPMVndIYbsOW7ozIQQzv8P93Ejnl05fmrlpBMYblbfAcCGL6vbznaXJmACJmACIyFw\/qmCFmnRMhf1y75F\/fHluKGSmK\/UfabQRrgpEXVEQpNF21qdwOQTmNVRONIETMAE9pLAYSx62T+EtIjCsr74F\/XHR8wiEbNAJCkkLpTdMOxdm9vLCTiBWc7IESZgAiZgAiZwZQIkLTlJoaRdDpbbfWW2lfGutwScwLQcVrq++24bllJb+moCJiDJEEzABC4RIFHJxrKOrWxTXyb6WJcJOIG5zMQWEzABEzABEzCBkRNwAjPyG+TlLSXgABMwgYkS4O\/AsU7VZTDRAemHeQAAEABJREFU2732tpzArI3MHUzABEzABG6SAH9lBX\/8l7+ELf+FbC7bv5gODnCBD5xu8j6MfWwnMNe9Q+5vAiZgAiawUQI8mPnLQ\/Nfxuay\/UvpSg7w2Sj0PRzMCcwe3jQv2QRMwASmToAk5vi4\/cvYXF7mAJ99PwPXXb8TmOsSdH8TMAETMAETMIGtE3ACswbyENrgzz9vS19NwARMwAT2lYDXve8EnMDs+x30+k3ABEzABEzgAAk4gTnAm+4tm4AJ7J6AV2ACJnA9Ak5grsfPvU3ABEzABEzABHZAwAnMDqB7ShPYPQGvwARMwAT2m4ATmP2+f169CZiACZiACRwkAScwB3nbd79pr8AETMAETMAErkPACcwa9EJog1NqS19NwARMwARMwAR2Q+BAE5jdwPasJmACJmACJmACmyEw+QTm0aNHQkO48KEhv+0mYAImYAImYAJfERhRMekEhsTkxYsXQtS73LHhQ9S7frdNwARMwARMwATGSWDSCcw4kXtVJmACJmACVyTgbibwhsCkExg+WXmz057KMn9PF5tMwARMwARMwARGQGDSCQx8+WoIDSUr+NCQnzG6SqlrcdsETOAgCHiTJmACoyEw+QSGxASRpPRRx4eG\/LnP6empQmhbZ2dnsszAZ8BnwGfAZ2CMZ4DnVVb71JrmddIJzLKkZJm\/vOWPHz\/WycnJG9PLly9lmcGyM8CbyKtXrzZ1VjzOAb7ufIb8PrPsfabrf\/bsWfO84pnFs+vNg2tilUknMJu8V0+fPtXTp\/9XM+StW7f04MEDywyWnoH79+\/r3r17S+N8nvx6GjoDPkM+G0NnY8he17WeP3\/e6MmTJ81za4qXSScw+ashPmmhnm8gberYqCPq2IZ0dHSko6PjN+47d+7o4OQ9r33P7969q9u3b6\/dz2fLr698BnyGfBbyWVi1DCHo+Pi4Ec+uNw+uiVUmncBwr0hMEPWssk0dZZ9LEzABEzABEzCB8RPYpwRm\/DS9QhMwARMwARMwga0QcAKzBubzT+Wa6JSawhcTMAETMAET2AMC01yiE5hp3lfvygRMwARMwAQmTcAJzKRvrzdnAiZgArsn4BWYwE0QcAJzE1Q9pgmYgAmYgAmYwI0ScAJzo3g9uAmYwO4JeAUmYAJTJOAEZop31XsyARMwARMwgYkTcAIz8Rvs7e2egFdgAiZgAiaweQJOYNZk6j9KvSYwh5uACZiACZjADRBwAnMDUMc1pFdjAiZgAiZgAtMj4ARmevfUOzIBEzABEzCByRO48QRm8gS9QRMwARMwARMwga0TcAKzdeSe0ARMwARMwASWEnDAEgJOYJYAstsETMAETMAETGB8BJzAjO+eeEUmYAImsHsCXoEJjJyAE5g1b5D\/GPWawBxuAiZgAiZgAjdAwAnMDUD1kCZgAtcm4AFMwARMYCGByScwjx49EhqigA8N+W03ARMwARMwARMYH4FJJzAkJi9evBCi3sWPDR+i3vW7fcAEvHUTMAETMIFRE5h0AjNq8l6cCZiACZiACZjAlQlMOoHhk5VFZJb5F\/W9YZ+HNwETMAETMAETWEBg0gkM++arIbSpZMV\/CgmqlgmYgAmYgAnslkB\/ArPbNQ3OTiLSdfbZyhgSF7QoDh8xZb9u\/fT0VCjbz87OZJmBz4DPgM+Az8DYzgDPqqz8zJpiOeoEhsTiOtBX6U\/MsuSFNTx+\/FgnJyf68Y9\/QlNffPELvXz50jKDhWeAN5FXr14tjPE58uto0RnwGdqv87HoXm7L9+zZs+Z5xTOLZ1fz0JrgZdQJzDLeqyYfQ+Os0\/\/p06d6\/vy5jo+PmuG+9rVf1oMHDywzWHgG7t+\/r3v37i2M8Tny62jRGfAZ8vlYdD76fHVdN88rnllPnjxpnllTvOxtArNK8sEnK8Qh6vkG0i7rtFG29ZVHR0fnycuxHj582Lhv3bqlO3fuWGaw8AzcvXtXt2\/fXhjjc+TX0aIzsN4ZMstFLA\/FF0JonlfHx8fi2aWJ\/uxlAkOyUSYki+4NcaiMyW3KUmWM6yZgAiZgAiZgAuMlMMoEhgQFgY0yK7dJOqhbJmAC4yLg1ZiACZjAtgiMMoEhQUFAoMzKbRIa6pYJmIAJmIAJmMBhEhhlArPsVpDQ7CqJeffddnUptaWvYyLgtZiACZiACRwKgVEmMCQnaNFN2GUSs2hd9pmACZiACZiACdw8gVEmMCQniO0vSmSIWeSn\/zbluUzABEzABEzABLZDYJQJTN46CQpykpKJuDQBEzABEzCByRG40oZGncDkHZHE5Hq3XOTrxrptAiZgAiZgAiYwDQJ7kcBk1E5WMgmXJmACJmACGyPggfaSwF4lMH2Et\/b1UkrShx+q+nTWLOPzz5vCFxMwARMwARMwgR0QGGUCQ1KSBZNc7yvxb0UhSDGqmn9f\/jEBEzCBDRLwUCZgAlcgMMoEhn10vy7K7aGSPpYJmIAJmIAJmMBhEBhtAnMY+L1LExgBAS\/BBEzABPaQgBOYPbxpXrIJmIAJmIAJHDoBJzCHfgJ2v3+vwARMwARMwATWJjDaBIZf2C13k9tDZRl7Y\/UQmqGDkvxjAiZgAiZgAiawOwKjTGD4Rd0s0OR6X4n\/WnJnEzABEzABEzCBvSMwygQmU8yfttAu67SzSGpyfZtlStuczXOZgAmYgAmYwLgI7Ho1o0xgSFYQcChRWaedhX1r+uwzzT95raT2qyT5xwRMwARMwARMYCcERpnA8KkKgghlVreNnUQG+5DwoyE\/9mV+YiwTMAETMIExEfBaDp3AKBOYdW4KScxQPIkJfkS9L27I3hdrmwmYgAmYgAmYwDgIjDqBIfEoMXXbpe+q9ZsY86prcT8TMIH9IeCVmoAJ7JbAqBOYEs1VPilxclISdN0ETMAETMAEpkNgbxKYqyIn8UGbSmZCaFeSUlv6agK7IeBZTcAETOCwCUw+gSFxQSQx17nVp6enQnmMs7MzWWbgM+Az4DPgMzC2M8CzKis\/s6ZYTjqBuW7SUt7wx48f66df\/7rCe++oVhQ\/L1++1KHK+17t3vMm8urVK58Tv1aufAZ8hlZ7rfk96YLTs2fPdHJy0ohnF8+rKWrSCcwmb9jTp091dHz8Zshbt27pwYMHlhksPAP379\/XvXv3Fsb4HPl1tOgM+Az5fCw6H32+uq71\/PnzRk+ePHnz3JpaZU8TmNVuQ\/7qiE9iqOdetHN91fLo6EgPHz58K\/zOnTuyzGDRGbh7965u377tc+LXypXPgM+Q32MWvcf0+UIIOj7\/P9yIZ9dbD64JNSadwHCfSFwQ9axl7Rx3qXz33cb0rvwbvPKPCZiACZjA\/hGY0Ionn8Dc1L1K6aZG9rgmYAImYAImYALLCOxFAsNXPt1PTZZtzH4TMAETMIHREfCCTGBjBPYigXHysrH77YFMwARMwARMYBIE9iKBGQ3pEJqlBH3elL6YgAnsGQEv1wRMYDIERpvA8LURmgxpb8QETMAETMAETGBjBEaZwJC48LURor6x3V53oLqWXr\/Wh\/r4uiO5\/2ES8K5NwARMwAQ2RGCUCUx3b4uSmEW+7jhum4AJmIAJmIAJTIPAKBOY\/MkLyQn1aaAewS68BBMwARMwAROYCIFRJjCwJXFB1MemENoVpdSWvpqACZiACZiACWyXwDYTmCvvjESGT2OuPIA7moAJmIAJmIAJTIrAXiQwkyLuzZiACZiACZjAWgQc3EfACUwfFdtMwARMwARMwARGTWC0CQxfGZWCYtnOdb5ewrcVpSS9844+Se\/JPyZgAiZwKAS8TxMYI4HRJjAkJqtojFC9JhMwARMwARMwgZslMNoEhm3nT1mWlcRaJmACUyXgfZmACZjAZQKjTmBY7qJPYbKfcisKoZkm6PyrJEkpnV\/8nwmYgAmYgAmYwNYJjD6B2ToRT2gCHQJumoAJmIAJjI\/AwScw+eup8d0ar8gETMAETMAETGCIwEEnMCQv+Ssq6kOQdmv37CZgAiZgAiZgAl0CB53AdGG4bQImYAImYAImsB8EliYwu94Gn4wMibXho7yK+PRl7X4hNF3yL\/I2DV9MwARMwARMwAS2SmDUCQwJxiq6DjESIMQ8K43z2Wf6sH6tpPMUxn8KSf4xARMwARPoJWDjDRMYdQJzw3tvhidxQSQxjWHgcnp6qqwccnZ2JssMfAZ8BnwGfAbGdAbys4oyP6+mWB50ArMsaSlv+OPHj3VyctLoxz\/+SeP64otf6OXLl5YZDJ4B3kBevXo16Pf58etn2Rm48hny6\/JgX3fPnj1rnlU8s3h2NQ+sCV72LoFZJ+nY5P16+vSpnj9\/3uj4+KgZ+mtf+2U9ePDAMoPBM3D\/\/n3du3dv0O\/z49fPsjPgM+QzsuyMdP11XTfPKp5ZT548aZ5XU7zsVQJD8sLXPZu6EYzFmIj6onGPjo50fHzc6OHDh03orVu3dOfOHcsMBs\/A3bt3dfv27UH\/hM+P97yh14XPkN9j132fCCE0zyqeWTy7NNGfvUlgVkkyrnKPSFzQVfq6jwmYgAmYgAmYwG4I7E0Csxs8nnVvCXjhJmACJmACkyawFwnMTX36cqU7++GH+ji+o1rR\/5ij\/GMCJmACJmACuyEwygSGhKUUaMp2t45\/ZPJyTMAETMAETMAEbpDAKBMYfidlHd0gHw9tAiZgAiZgAiawNQKrTzTKBGb15TvSBEzABEzABEzgEAnsRQKTvzI6xBvkPZuACZiACWyPgGfaHwJ7kcDkr5NGkci8+25zd9+V\/yEk+ccETMAETMAEdkRgLxKYzKZMZLLNpQmYgAlMh4B3YgImsCqBvUpg8qZIZPg0Jrd3VX7++a5m9rwmYAImYAImcNgE9jKB4ZbtLIkJgekV5OxF\/pkcAW\/IBEzABPaFwF4kMGP4tOXNDa1rxY9f60N9\/MbkigmYgAmYgAmYwHYJjD6BIXnh05Y+LNjx9\/ls20cCXrMJmIAJmIAJrEZg1AkMyQlJympbcZQJmIAJmIAJmMChEBh1ArPtm+D5TMAETMAETMAE9oPAqBOYVT59WSVmP26FV2kCJmACJmACe0lgJ4sedQKzChG+ZlolbpMxIbSjpdSWvpqACZiACZiACWyXwKgTmF0kJ9vF79lMwARMwASuTcADHCSBUScwo7wj87mq99\/RJ3p\/lMvzokzABEzABEzgEAhMPoHhUxw0dDPxoSH\/JXsIjSkoyT8mYAImIMkQTMAEdkBg9AkMycUiLWJGP37JF1HvxmLDh6h3\/W6bgAmYgAmYgAmMk8DoExiSi0UaJ1avygS2SMBTmYAJmMABEhh9AnOde0Lic53+y\/qmtCzCfhMwARMwARMwgZsgMOkE5iaAKYRmWH4HJqWmeugX798ETMAETMAEtk5g1AnMpj5B4fdb+sbChg8tI396eqqsMvbs7EyWGfgM+Az4DPgMjOUM5GcVZfm8mlp91AnMKrBfvHixMIzkhERlKAgfGvJn++PHj3VyctIo210r88cAABAASURBVChfvnwpywyGzgBvIK9evfIZ8evkymfAZ8jvL0PvL0P2Z8+eNc8qnlk8u3hWTVF7ncCQnKChG4NvUXKCf6hv1\/706VM9f\/68Uen7q796oAcPLDPoPwP379\/XvXv3fEb8GrnyGfAZ6n9t+T1nmEtd182zimfWkydPykfWW\/V9b+xtAkPyQXKCFt0E4rJyHG3q9KWOqGMb0tHRkY6Pjxvp9Wu9F143oXfu3JFlBkNn4O7du7p9+7bPiF8nVz4DPkN+fxl6fxmyhxCaZxXPLJ5dzcNqgpdRJzAkFqUyf2zLEg5iiSmFDWGjRNQR9XV0fj6a8JSawhcTMAETMIG1CDjYBK5HYNQJDFsjucgicUG08VkmYAImYAImYAKHSWD0CUx5W0hcEElMad9F3Z\/A7IK65zSBzRHwSCZgAvtNYK8SmIx6LElMXo9LEzABEzABEzCB7RLYywQGRLtOYt59l1VIKbWlryawHgFHm4AJmIAJXIfA3iYwbHrXSQxrsEzABEzABEzABLZPYNQJDAnK9pGsMOP772v2\/XdUaa7PP9de\/njRJmACJmACJrDPBEadwKwCdidJTgirLM0xJmACJmACJmACN0RgRwnMarvhTxutotVG23xUkH8BRv4xARMwARMwgR0QGHUCAw8+YRlS9lPuSintambPawImYAImcHAEvOE3BEafwLxZ6UgrKY10YV6WCZiACZiACUyYgBOYCd9cb80ETMAENkzAw5nAaAg4gbnKrfjqL4F5V8l\/D4z8YwImYAImYALbJ+AEZvvMPaMJmMBVCbifCZiACXxFYPQJzKI\/hcQe8FPuUintcnbPbQImYAImYAKHR2DUCczQnz7q2rd+22Yz6fVr\/TCcl1uf3BPukICnNgETMAETGAmBUScwI2HkZZiACZiACZiACYyMwKgTGL4e6mpM\/EJoV5NSW9741ROYgAmYgAmYgAk0BEadwLDC7tdFOaHBt4qWxS\/zL5ojhNabUlv6agImYAImYAImsB0C6yQw21nRkllyQkPisSRUxCyKX+ZfNr79JmACJmACJmACuyGwdwlMxkRiQgKS2y5NwARMwARMYJwEvKqbILC3CQwwliUx+Im7KX3199n5L7O7KcAe1wRMwARMwAQGCIwygeGTFcSaKRH1TYsEh7ER9ZXHn8+ld95R9f335R8TMAETGDsBr88EpkhglAkMyURXJBmoexOI69q6bfr1xWU7PurdfmX79PRUWaWd+s9+dqazM8sMfAZ8BnwGfAZ2fwbys4qSZ9RUNcoEpg82SQZalmh0+xJPv6593fbjx491cnLS6A\/+3b9rulc6\/yRG0pdffqmXL19aZnDpDPAG8urVq0v2wzovfm1c5377DPn8rHt+nj171jyreGbx7Dp\/TE3yv71JYDL9dZKRTSUvzP306VM9f\/680e\/8\/u9jeqP\/+T9\/SQ8ePLDM4NIZuH\/\/vu7du3fJ7vPi18uqZ8BnyGdl1bOS4+q6bp5VPLOePHmiqf7sXQKz7o0gicnKfWlTJxmijqhjG9LR0ZGOj48bhRCkEJrQoPYvgblz546scTLY5X25e\/eubt++7bPh18eVz4DPkN9X1n0P4xmVn1c8uzTRn0knMCQlpfI9xFbWy3a2Ly2rqgmpNPefQpJ\/TMAETMAETGC7BCadwGwX5dBstpuACZiACZiACWyagBOYqxL9zd9sev6mPvUnMA0JX0zABEzABExggwSWDOUEZgkgu03ABEzABEzABMZHwAnMVe9JXUuvX+v74eNmhJSawhcTMAETMIFpEPAuRk7ACczIb5CXZwImYAImYAImcJmAE5jLTGwxARMwgd0T8ApMwAQWEnACsxDPcmcIbUxKbemrCZiACZiACZjAzRNwAnNNxiG0A6TUlr6awEQIeBsmYAImMGoCTmBGfXu8OBMwARMwARMwgT4CTmD6qNi2ewJegQmYgAmYgAksIOAEZgGcpa6U9HF8R5\/pPf9ldkthOcAETMAETMAENkfACUw\/y9WsITRxQUmffy7\/mIAJmIAJmIAJbImAE5jrgg6hGeFdJfnHBEzABEzABA6bwPZ27wTmuqxDaEbgU5im4osJmIAJmIAJmMCNE3ACc13EITQjfBqTfw+mIeGLCZiACeyOgGc+HAJOYK57r999txnhN\/Wp5vOm6osJmIAJmIAJmMANE3ACc13AIbwZ4dNP31RdMQETOEgC3rQJmMC2CDiBuS7pum5GqBWV4txfI8k\/JmACJmACJnDzBCafwDx69EioDyX2Un0xK9nqWu9XrzVXpflc\/jGBnRHwxCZgAiZwKAQmncCQnLx48UKIevemYs\/q+tZqf\/yxPvig7eGvkVoOvpqACZiACZjATRKYdAJzk+C6Y9d1a4mxLQ\/z6l2bgAmYgAmYwHYITDqB4dOVVTDy6cyqsYvGq6rWG2Nb+moCJmACJmACJnAzBCaVwNwMotVH9ddIq7NypAmYgAmYgAlch8BBJDCb+ITl9PRUWWdnZ+rTt7991tyLGKWf\/aw\/pq+fbWblM+Az4DPgM7CpM5CfVZTNQ2n5ZS8jJp\/ALEtelvnzXX38+LFOTk4a\/eAHP9DLly979c1v\/kXT5Xvf+7LXP9TP9n6e+86FN5BXr175LAy8Xvb9\/m5j\/T5D03xvuMmz8+zZs+ZZxTOLZ1fzUJrgZdIJzKrJySr39enTp3r+\/Hmjuq714MGDXv3e793Ra72jH\/\/kf+v1D\/WzvZ\/nvnO5f\/++7t2757Mw8HrZ9\/u7jfUfxBny+djoewTPqPy8evLkySqPuL2MmXQCwx0hicmijWhTrqOjoyMdHx83CiHozp07vfqt37olVVUz9J0\/\/MPemKG+tvcz3Wcud+\/e1e3bt30OBl4v+3xvt7V2n6HpvS\/c9NnhGZWfVzy7mgfSBC+TTmD4k0Wl8v3D1lfPtuuW6YOP2iG+\/30pxrbuqwmYwFgJeF0mYAJ7SGDSCcyu7keoK6XQfgqjDz+U3nlHeu89aT6Xf0zABEzABEzABK5PwAnM9Rn2j\/Dxx5rpI\/HPC4iflKT336dmmcDbBNwyARMwARNYm4ATmLWRrdYhVEH1ZzP9sP5E76j9d5LeC681m63W31EmYAImYAImYALDBJzADLO5ticE6fyDGH32mfT96pPmX6rm12L4Nunag29uAI9kAiZgAiZgAntHwAnMFm5ZCNInn7QKQUpJuvRt0ny+hZV4ChMwARMwAROYBoHdJzDT4LjSLqqqTWKqSprPv0piYpT4JV8ymvlc\/jEBEzABEzABE1hOwAnMckYbjQih\/VqJQedz6cNPa6VwntFgIInh+yVEPWs2w2uZgAmYgAmYwBsCh15xArODExBC+0kMU8covZc+UVSt5iclKSVpPpfmc2k+l2azxuWLCZiACZiACZhAS8AJTMth69eqUvPLvR99JNW19MPqY72j13pPnzV6X58IzerPNJttfXme0ARMwASWELDbBHZLwAnMDvmHIM1m7VdK\/JIvf1rpg4+CkoLmqoS+H4P4k0v8mgzfLM3nevuHvyhvNpNmMylGaT5\/2++WCZiACZiACUyQgBOYEd3UEKTZrP1khmSGpIZPaKqqXWRKUv61mNZyfo1RTYZDlkMycyngPKbvv\/m8z2qbCewNAS\/UBEzgsAk4gRnh\/Q9BCkGqKmk2a39fhoSGZIblzucSn8jMZmo\/vsGB6vrccP7ffK6F\/3QBH+WQ6Mzn58H+zwRMwARMwAT2j4ATmD25ZyFIs1n76UxVtYvmQ5f3vl9rdv6\/GGb6UB\/r\/fCZ5joPSEnNxzXq+QmhNfKJTYxSSm07JSnGtu7rEgJ2m4AJmIAJ7JKAE5hd0r\/C3CG0n8jw9VIIUkpqvkHKucg8BTW\/\/KuP1PxScN+\/IUnnqpJSkujIJzJ8pENJWwt+UpJSkubzBUF2mYAJmIAJmMDNEnACc7N8b2z0qmo\/jcm5SF233ybR5tskfXT+cc357Cmp+SDm0jdGBNa1FIIUwnnk+X8hSHV9XlnwH0kOYsBczmZSSgs62WUCJmACJmACmyXgBGazPLc+WlW1n8jwby7VtVRV0mwmzWZtgtMkM+erms\/VJDLkHLOZNJtJs3c\/1vzjz9rA16\/b8uOPm2+R5vPzTkP\/hSCFIKUkzedqPgJiYJTSUK\/WPptJMar55IckaDZr7atcZzMppVUiHWMCJmACJjBxAldMYCZOZSLbC0Gazdq8JCcyKanJN\/j9GUQOMZ9fbHg2u8gtyEfwx3jhV050+K1i9NFHUl23ASlJKbX1vitfUzEpX1PFKM3n7WKYKMa+Hm\/b6Essms2kGKX5XJrNJMbWij8pSfO5FKMUoxTjcMcYpdlMms+llKSUpJSG47uelC4sKUkpXbRdMwETMAETuDIBJzBXRrc\/HUOQZjOJ3OOjj6RS7IIkZT6XZjM1yU0IUghSStJ8rubDEnKGGKX5XEpJSum8ZwjSbCadf2ojBiehOTcP\/vfRV5PXdduHr7GqSkqpnWRZEkJ\/Bk9JzUJJhFg8iU0IeIYV48UcbIZ+9M8a6vnpp+1cxNMvi7VSn82Geoqk6s7Xv65fPTnRrW98QyI+i\/GYWyv8pCTN59J8Ls3n0nwuzWYrdPwqJCUpJWk+l2KU5nMppa+cA0VK0nwuzedSSm1QSlJK0nzetle9piTN59JsJs1mUkrDPWczaTaTZjNpNpPm8+HYdT0prdvjavEpSfO5FGN75mazq41z3V4pSSlJ87k0n199tJSk+Xz9\/ilJ8\/n6\/abSIyUppcu7sWVjBCafwDx69EhoiBg+NOSfmn02k2YzaTaTZrM2mWGPPE9zHvDBB+2nNuQjZc7A85a4\/Awun+EpnY8SglRV5xUpJWk+b6oXl9lMms3a5KWupaqSSGKYJASpri9i+2qzmUSi9NFH7cLrWqoqKYR2nL4+2Fgoi4+RlhSCVFVSXUt1LdV1a++7fvCBVNdSVUkhSCFIIbSRKalJpNrW5SvrPLfeOj2V5vPz2lf\/pSTN51KMXxkGCtaNAA74UtwsfANd33xfSN8s+sOBEttQX+z4iUPUmYsSYSNmSDGqyXqJIx5RZ80ohKGeLU9isuhXzk19uLeaJHE2k2K8WAN9EOtY1BcfMbOZNJtJKUkpSfO5FKMUIxHDilFvuLNuWMeo5owwP+3h3tJsJsUoxSjFKMXY7OHOb\/92kwQv6vqGN\/Mi5mMviDZaNECM0nwuzedSSlJKUoxv72eoP\/vKYh6U56fOGmazod6tPaW2LK8pSbNZaemvpyTN51KMUozSbCbN521sSm256JrXnsu8ZtaNbVHf+VyazVpOxM5mUozNfWvOImMs6k8fNJtJs5kUozSfSykt6nXZl5IUY7sO5kSzmZTS5dgJWSadwJCYvHjxQoh6975hw4eod\/2H0J7NpLpudxqCxPN6Nrtoz2ZSzhmqSqoqKQQphDYmJTXvz7xeEK\/F\/Povy9msje+7pnqm9MlnbWLTF9C1zWbSbNbGf\/Lw1z8iAAAQAElEQVRJm22F0I1q2\/O5VFVSCG3SQ1aG6McnR1lt9OVrVb09D30RUHJ5uVdrmc305Z\/+qX7x5InO\/uiPWpC530cftetpI\/uvIbT2EKSqkqpKqiqpqqS6lthDG3H5Op9LKUkptb4QpKqS6lqqKol1tJ7+awhSVUlVJYXQxoQghSBVlZoHZmt9+8pN5xDEKM3nUkpSCFJVtfv96KO347st\/KWqqo1ISUqprQ9dmTslNQeyXEOODyHXhsuU2v4kUBxoxLiMh4Z7tkzmcykEqaqkum7PTl23vThrba3\/ypzMUSpGaT5XkwT392qtMUrncW+ENQQpBKmqpKrCgvrFnOwTsWeEjTFDWHzWYpRilGKUiEfMEoJUVVJK0vlrAdOgmI+kB1FnHQgm2IY64svxrBfRh77ZN9Q322OUYpRilGKUWH9KUkpSjDmqv2Qe5qNPjHrr7NEjBK7DilGKse3HOKyfMdkT60fDvcWnvG8SJfqyjpSklNoxNe2fSScw69w6kph14qcUy\/tqfmYMvc9g53mJeG5n0aYvPFKSYpR4DYUghSClJNHmtclrkXF4nfEapY14raJczzE5jjZj5Dmox0jrbaUkpfS2TVXVvvmyYAYKoRNwjWYIyzuHoC\/OE5jmYZajz21iLSjb+krWTKJBCehS3LSq6uvV2nIsfcsx6IevjRq+0o84RD2PQR0b4\/T1xsf+OBTUiUfU2S\/q65dt+EvRr5ybeo7tlqwJMXdVtQlT7k8\/1tHt020Tk\/uzD1RVUl1Ldd2Nvmiz5qpqExbGYF7WUtcXtovo\/hrz1rVU11JVSVXV7OHL\/\/gf9fKP\/7i\/T7bSlzmz8n7zWrDn2L6yrqWqkqpKCkEKQQqhmV+MUVV9vVob+8xiHpTnp07\/NnL4GsKFLyWJF3lKUggtvwvv2zXmCUGqKqmupbpu11xVF3G8uVy0Ltfy2nOZ18y64Xq5x4UlhHY++tCf+Lpu18zaGOMi+nKNPoh+qK6lqpJCuBw7ZEmp9YTQzsucrIfxQmh9E71OOoFZJSnhkxc00fu78rZ4\/63rlcObwBCkqpLoy2uV1wyvRUpeQ1m067rp0vwflBgl3p9aixSCFELbSklvYmKUiCP5yQkP70XUSW5IeHIdexZ92tHaa0oSttyHONaMUmpjll3pT\/yyuG37U5JS6pm1qqSqkkLocd6wiRsPrKqSQnh7squ2QpBCWNw7BKmuJebm0FFW1eI+XW8IEv3ozz4QdQ426sbndu5T19nydhnC2+2+FmMwB2JOhK2qdPbwYV+PC9tXcTqPbXThWa1Wzsmesxh32Qh1LdW1VNdS3\/whLBuh\/RSVNxHE3KwHUa\/rxf2JgRXxiDXTZiyEf9EIdS3VtVTXUl1L7CEEKQSJsRb1ZWxiqkqqa4k6a6jrRb0ufHUt1bVEP0Rf1s64rB1dRF+u4c+xlHUthSBVlcR4l3tMyjLpBGaVO0WSg5YlMaenp8o6OzuTdZnB3\/k7Z\/r2t89Emfk8fNi2\/+iPzvQ\/\/seZfv\/3W+X2\/\/pfrR0fyv7f+Z0zEfOf\/3Mbn+9lHo85sJFYxCilRKsVSc1\/+S9njY3XMG0UY+tPSU2SRGJEMoNIbkrRLws\/\/XM89ry\/lHTpLKQkpXTZnvt0y5Skcsyun3ZKEnuljlKS6MPasmJcfc48RkpSjFKM6\/Wl\/00ope2uIyUpRulnP7t8ntlfSlKMEqxL\/vhWUUpX209Ki\/ulJMUosa5V1rFXMQ8f6uzb3241gffalPTmV6Nu5H7Bq8MpP6so23e9aV4PIoEhOSFJuc4tfPz4sU5OThr94Ac\/0MuXL601Gfz1v\/5S\/+gftfp7f++laJccaWf\/P\/tnL0XM3\/ybbfyLF5\/pj\/\/4ZaMf\/eilEO0nT36hb37zL\/T8+c9FDHXu8ze+cUt\/9++eNYlKShKJz5Mnv2jicj\/6EpuSFKMUoxSjFKOafiQsKKW2P2Ok1Pr+xt+4JUTyQFkKG8L29a\/f0T\/4B\/+nvve9v9Q\/+Sf\/n\/7Fv\/jFW+cGG7HMQ1ny+G\/\/7edNH5I1fCRRlLlNH9aU90ACxpw5hrEZgzEpmfsf\/sMvmwQzxxFLP0T9P\/yHP2\/WRzyiD6If42U\/Y64ixqAPY2TRpi8+bIzNnvKaKGnn+XIMbUS7VB6PMVcR89KHsdgze\/+1X7vVsKY\/fnysI\/thnfmzXvxZrIXxsmjjYw\/0ZxzajI0YP8fQhzaijp3xcz\/K733vS\/3Jn3xxfna+EL48LutmXbQZd10xJ+OxPuZhjagchxhszEFJO4u1suZufPaX9lzHxziMV4p1YEc5tq+kP8o+6vTJe+iup4zDx5qzsm\/VkrnoS7lqH+JhS\/KbUvveQRv7ojGYA5VrhlFmxn4RbeK6Y\/3rf\/1\/62\/\/7Z\/o137tVN\/4xv+rP\/\/zp+f\/R2vJp3i8keyZJp\/AbCJ54Z4+ffr0\/OH3vFFd13rw4IG1ZQa\/8Rv33mJO+w\/\/8K7+7b+9pb\/\/93+58VHnkxvu2enprebTVD6V5dMdYonL\/Wj\/5V9+2XwyREwpvj4+v83Np7vY6Y\/4RCgERm8VQluW1xCkEFoLa\/iTP\/nf9S\/\/5S83+u537+nRo\/f0b\/7NA\/3Tf\/qgsREZgs4\/4bt1niD\/qv7Tf2p9Jye\/2vh\/+tM7zXghtDG06cP6+LSZdbHeqsJ6EcOcjJHF3D\/5yS8p9w9BCkFiHHqy1sePH+hb33rQrIN+9EH0Yzz8rB8fIpZ9ZLEv1v\/f\/\/vFHujDGFm08xjYGLtcE2uhnefLMbQR7VJ5vDxmXlNeC+thfdhzDH0Yi7lC4KqGNXtCpQ8+8A2hZct68WexFsbLoo2PPYRweWzGzzH0oY2oY2f8tlc737\/6V\/\/HeRL8G+fn5VeEL49bVW0Ubfrn\/cIe\/dVfPRCiDgP2j2CB6MN4jMK9Z80IO2Mh1oSNOSjxZbFW\/JkpY2cfZbZTx4eoMw7jlWId2BExrJf3WNZPnfWW4+UY5qdP3gNt1s2eEf1pE4+PNWfl8fATy3yIPsyJDdEmJvdnLISNONbG3hB1RJ0Y5mJtVdX+egp1WGPP83\/nO7\/a3Kc8N+PSF+U5iYdRZsY4iDZxiHnpy9x\/8Ae\/qy++eKIvvzzWX\/zFNxvdunVKl0lp0gnMppIX7vjR0ZGOj48bhRB0586d9eU+W2H2u797q\/mraUg88tfCi+7X3\/pbt8RDqhQf9dIfYc\/9f+u3bokx+eoZlXXaCBui\/qd\/+uV50vvz5qszHoJVxWmS\/vk\/v6N\/\/+\/bxAQ7iUhVtQ+sf\/yPL3zMzRoYL4t4bIi1I9bLGMxJHD7imI03zPMj2+wRexmXY+mX43lTpF\/uk9eAv6rwtOtkXGLZRxb7Yv2\/\/dvtHoiuKokxsqoKq8T4VaXm7yXqrinPVVUS\/Vg3NkS7VFW143Et15TXwnpYH2slJs\/LGMwLA4Sd\/jkm+5gbvsQg2qwji3GqSqoqqaok2ij3p09VXTALQcJP\/6qSQpBCkKpKws749OWeUOfrVD5pq6oLVoxJDGVVtWPn\/cIe8ekfog4D9o9ggUJox2MMxHpCuBiL8eARQhuHP7MJQWKtVYWl7cPYtEKQQqDW2hkDHwpBoh\/7Yv1ZtBk\/hLYP6717945YP3XWy4ghcL2IYewQ2t\/Tpz9e1s2eEf1pYw9BqiqJ+asKSzsOfmKZD9GHObEh2sTkuehJHRtxrI29IeqIOjEhtOzYJ\/NyT1lnVTFKO\/9\/\/a+3mn0yF2LcEKQQpKqS6IdghBiLcfI9YyTmYl76MncIEn2I\/b3f+3907953CZucJp3AcLdIYrJoI9qUL168OP9\/w+3fE0MdmzUNArx40a53E4LOk94vxQMQ8YaS33iqqn3jxR5CW2fNIVy86fGGhS3vIwSJ+NKWfbkMQcJPXH6jY848VlXlyLdL4oljjbkffVAer\/QRi69UfnMOod0DMfQpY2jn8akzb1VdrCUECRs+RN88P3bapYhhPFTOx1roh4jPcWVMVbXzhtD+Hil9iCOmqlpfeQ1BYjzWkZXHph+ijaqq7RlCe28ZEz8lfvrnNjbq2Bm\/qtq+1J89O2u+OuXTP\/pUVevjGkI7NutGxFeVVFVSCERIIUjYGTvPQZ05GS8EKQSJOjbEWCFc3EN8KDMmhjEYL9vKOv5sp46PeOqUrKeqpKqSqkqizfj4mbtduRSChA8bY+BHtKvqYn1VJZX9q0qqKimENib3pWR+SsahzGOVc1aVVFVSCK01hJYzfdhX7sPa8niMRR1RR8SzrnaU9kobH+PgZyw8+WumENpPa\/ARx3iIuVBVES2FIDFWGcdYxGKjrKr2r8b4pV\/6Sdtpj699S590AkNSUioDwFbWy3a2uzSBmyIQgsQbD29OIbw9C286vPngD+Ft31VbIazeMwSpqpbHhyCFIPGGWop1s69N72H5itqIEKSqklgTa4Enol1VbcyiK32qalHE1X0hSFV19f6LerJuxF7hj7gH+SGJPTOgREPjhSAxFv0ph+JKewhSVZWWth6CFIJUVdKiOdvo9sqcrBuxBtaOrapafwgSbfZI2VrbawgSNnyI\/rSrqvWX1xCkqpLw51jiEW1EPa+jqi565z6sjX1VlVRVEnVUVVJVXcQP1UKQGIt5yuSjqoZ6XLaHIFWVxLyMRXk5apqWSScw07xl3pUJmIAJmMCmCYQghTA06s3aQ5AOLfnYBFEnMJug6DFMwARMwARMwAS2SsAJzFZxezITMAETWJ+Ae5iACVwm4ATmMhNbTMAETMAETMAERk7ACczIb5CXZwK7J+AVmIAJmMD4CDiBGd898YpMwARMwARMwASWEHACswSQ3bsn4BWYgAmYgAmYQJeAE5guEbdNwARMwARMwARGT8AJzNJb5AATMAETMAETMIGxEXACM7Y74vWYgAmYgAmYwBQI3PAenMDcMGAPbwImYAImYAImsHkCTmA2z9QjmoAJmIAJ7J6AVzBxAk5gJn6DvT0TMAETMAETmCIBJzBTvKvekwmYwO4JeAUmYAI3SsAJzI3i9eAmYAImYAImYAI3QcAJzE1Q9ZgmsHsCXoEJmIAJTJqAE5hJ315vzgRMwARMwASmSWDyCcyjR4+E+m4f9lJ9MbZdkYC7mYAJmIAJmMANEph0AkNy8uLFCyHqfRzxZfX5bTOB6xB49eqVfvjDH4ryOuO47+ES4Oz4DB3u\/ffOhwlMNYEZ3rE9JrBFAjx8fvSjH21xRk81NQI+Q1O7o97PpghMOoHhk5VloPhkBi2Ls98ETMAETMAEpk9gf3Y46QRmldtAkoOWJTGnp6eyzGDdM5DP4Lr9HO+zls+Az5DPQj4LVynz+ZlieRAJDMkJSUr3BvbZujEPHz7U0dGRHj9+rJOTE8sM1joDnBvOFKXPj18\/VzkDnJ1DOkNXYeQ+w68tzg\/PMJ5lnKMpafIJzFDywk3ER7lI3PSnT5\/q+fPnlhn4DPgM+Az4DOzdGeAZtug5t6++SScwJCirfMqy7OaRQwTCqQAABE9JREFUxBwfH8syA5+BqZ8B789nfHpngGfYsufcPvonncBwQ0hismgj2pQkN9QRdWyWCZiACZiACZjA+AlMOoEhKSmVbwe2sl62s92lCeyCgOc0ARMwARNYjcCkE5jVEDjKBEzABEzABExg3wg4gVlyx\/h6CS0Jm4jb29gEAc5LqXLMbC9trptAJsD5yPVcYkO5nUtsKLddmgAEumeCdilisrI9t\/etdAKz4I5xc\/l6CVFfEGqXCbxFgDOTlR2coWyjnu0uTQACfWcCW9+ZGbIzjnW4BDgXfbvPZ4gy+4mljahn+z6Vo0pg9gmc12oCJmACmyTAg2ST43mswyNwaGfICczhnXHveAsE+H80aAtTeQoTMAETWEiA9yK0MGgPnU5g9vCmecnjJ8D\/E0JTfNMYP32v0ARMoCTAexGa2vuRE5jyLrtuAhsgwBvFBobxECawPwS80tESmPL7kROY0R47L2xfCUzt\/+Xs633wuk3ABKQpvx85gfEJNwET2HcCXr8JmMABEnACs+Cm89Eb2SuiviDULhN4Q4CzwplB1LODOjZEPdtdmsAQAc4J5wVRz3HUsSHq2e7SBLoEOB+cE0Q9+6ljQ9SzfZ9KJzBL7hY3Fi0Js\/uQCfTsnTODui5sqGt32wQg0Hc2sCH8pbCh0ua6CfSdCWyoSwcb6tr3pe0EZl\/ulNdpAiZgAiZgAibwhoATmDco9rbihZuACZiACZjAwRFwAnNwt9wbNgETMAETMIH9J3D9BGb\/GXgHJmACWybALw4yZbfEtopyv1ViHWMCJjBNAk5gpnlfvSsT2AoBEokh3fQC+ua96Tk9vglskoDHuh4BJzDX4+feJnDQBPgTDFmAyHVK2lndZAM7trKkvo6Yo9Q6fR1rAiaw\/wScwOz\/PfQOTGD0BMpEgzoLpiyFLSsnN0PtbHd5HQLuawL7TcAJzH7fP6\/eBCZFICcuJDa53t0gdvxdu9smYAKHRcAJzGHdb+\/WBHZKgOQjL4Cy2yYx6dqIs0zABEygS8AJTJeI2yZgAlsjsChhwcdCSGj66viyyphsc2kCJjBtAk5gpn1\/vbtBAnZsm8CqSUZOVvrWt8jXF2+bCZjAdAk4gZnuvfXOTGAvCJCUkNz0LRY7\/j5ftq0Sk2NdmoAJTIeAE5gd3UtPawKHROAqScYqfVaJOSTO3qsJHBIBJzCHdLe9VxPYIAGSh1IMXbapY0PLPkUp\/fRDpY0xSuFHi2LKeNdNwAQmQ+DNRpzAvEHhigmYwDoESB6WaWg8+i3yLfLTDz+ibpmACRwmAScwh3nfvWsTMAETMIGrEHCf0RBwAjOaW+GFmIAJmIAJmIAJrErACcyqpBxnAiZgArsn4BWYgAl8RcAJzFcgXJiACZiACZiACewPAScw+3OvvFIT2D0Br8AETMAERkLACcxIboSXYQImYAImYAImsDoBJzCrs3Lk7gl4BSZgAiZgAibQEPj\/AQAA\/\/9hcPw0AAAABklEQVQDANyd5TVakYVmAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:218b7ab0]
%   data: {"dataType":"text","outputData":{"text":"[12:37:22][INFO]  訓練完了。最終train\/val: 2.5966 \/ 2.6132\n","truncated":false}}
%---
%[output:38f110ff]
%   data: {"dataType":"text","outputData":{"text":"[12:37:23][INFO]  --- R05 | Section 8: SMILES Generation by Temperature Sampling  [Research L4] ---\n","truncated":false}}
%---
%[output:0e08489c]
%   data: {"dataType":"text","outputData":{"text":"[12:37:23][INFO]  300 SMILESを生成中 (T=0.80) ...\n","truncated":false}}
%---
%[output:13e73fdb]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   0% (  1\/300) 生成中 (RL前)\r[----------]   1% (  2\/300) 生成中 (RL前)\r[----------]   1% (  3\/300) 生成中 (RL前)\r[----------]   1% (  4\/300) 生成中 (RL前)\r[----------]   2% (  5\/300) 生成中 (RL前)\r[----------]   2% (  6\/300) 生成中 (RL前)\r[----------]   2% (  7\/300) 生成中 (RL前)\r[----------]   3% (  8\/300) 生成中 (RL前)\r[----------]   3% (  9\/300) 生成中 (RL前)\r[----------]   3% ( 10\/300) 生成中 (RL前)\r[----------]   4% ( 11\/300) 生成中 (RL前)\r[----------]   4% ( 12\/300) 生成中 (RL前)\r[----------]   4% ( 13\/300) 生成中 (RL前)\r[----------]   5% ( 14\/300) 生成中 (RL前)\r[#---------]   5% ( 15\/300) 生成中 (RL前)\r[#---------]   5% ( 16\/300) 生成中 (RL前)\r[#---------]   6% ( 17\/300) 生成中 (RL前)\r[#---------]   6% ( 18\/300) 生成中 (RL前)\r[#---------]   6% ( 19\/300) 生成中 (RL前)\r[#---------]   7% ( 20\/300) 生成中 (RL前)\r[#---------]   7% ( 21\/300) 生成中 (RL前)\r[#---------]   7% ( 22\/300) 生成中 (RL前)\r[#---------]   8% ( 23\/300) 生成中 (RL前)\r[#---------]   8% ( 24\/300) 生成中 (RL前)\r[#---------]   8% ( 25\/300) 生成中 (RL前)\r[#---------]   9% ( 26\/300) 生成中 (RL前)\r[#---------]   9% ( 27\/300) 生成中 (RL前)\r[#---------]   9% ( 28\/300) 生成中 (RL前)\r[#---------]  10% ( 29\/300) 生成中 (RL前)\r[#---------]  10% ( 30\/300) 生成中 (RL前)\r[#---------]  10% ( 31\/300) 生成中 (RL前)\r[#---------]  11% ( 32\/300) 生成中 (RL前)\r[#---------]  11% ( 33\/300) 生成中 (RL前)\r[#---------]  11% ( 34\/300) 生成中 (RL前)\r[#---------]  12% ( 35\/300) 生成中 (RL前)\r[#---------]  12% ( 36\/300) 生成中 (RL前)\r[#---------]  12% ( 37\/300) 生成中 (RL前)\r[#---------]  13% ( 38\/300) 生成中 (RL前)\r[#---------]  13% ( 39\/300) 生成中 (RL前)\r[#---------]  13% ( 40\/300) 生成中 (RL前)\r[#---------]  14% ( 41\/300) 生成中 (RL前)\r[#---------]  14% ( 42\/300) 生成中 (RL前)\r[#---------]  14% ( 43\/300) 生成中 (RL前)\r[#---------]  15% ( 44\/300) 生成中 (RL前)\r[##--------]  15% ( 45\/300) 生成中 (RL前)\r[##--------]  15% ( 46\/300) 生成中 (RL前)\r[##--------]  16% ( 47\/300) 生成中 (RL前)\r[##--------]  16% ( 48\/300) 生成中 (RL前)\r[##--------]  16% ( 49\/300) 生成中 (RL前)\r[##--------]  17% ( 50\/300) 生成中 (RL前)\r[##--------]  17% ( 51\/300) 生成中 (RL前)\r[##--------]  17% ( 52\/300) 生成中 (RL前)\r[##--------]  18% ( 53\/300) 生成中 (RL前)\r[##--------]  18% ( 54\/300) 生成中 (RL前)\r[##--------]  18% ( 55\/300) 生成中 (RL前)\r[##--------]  19% ( 56\/300) 生成中 (RL前)\r[##--------]  19% ( 57\/300) 生成中 (RL前)\r[##--------]  19% ( 58\/300) 生成中 (RL前)\r[##--------]  20% ( 59\/300) 生成中 (RL前)\r[##--------]  20% ( 60\/300) 生成中 (RL前)\r[##--------]  20% ( 61\/300) 生成中 (RL前)\r[##--------]  21% ( 62\/300) 生成中 (RL前)\r[##--------]  21% ( 63\/300) 生成中 (RL前)\r[##--------]  21% ( 64\/300) 生成中 (RL前)\r[##--------]  22% ( 65\/300) 生成中 (RL前)\r[##--------]  22% ( 66\/300) 生成中 (RL前)\r[##--------]  22% ( 67\/300) 生成中 (RL前)\r[##--------]  23% ( 68\/300) 生成中 (RL前)\r[##--------]  23% ( 69\/300) 生成中 (RL前)\r[##--------]  23% ( 70\/300) 生成中 (RL前)\r[##--------]  24% ( 71\/300) 生成中 (RL前)\r[##--------]  24% ( 72\/300) 生成中 (RL前)\r[##--------]  24% ( 73\/300) 生成中 (RL前)\r[##--------]  25% ( 74\/300) 生成中 (RL前)\r[###-------]  25% ( 75\/300) 生成中 (RL前)\r[###-------]  25% ( 76\/300) 生成中 (RL前)\r[###-------]  26% ( 77\/300) 生成中 (RL前)\r[###-------]  26% ( 78\/300) 生成中 (RL前)\r[###-------]  26% ( 79\/300) 生成中 (RL前)\r[###-------]  27% ( 80\/300) 生成中 (RL前)\r[###-------]  27% ( 81\/300) 生成中 (RL前)\r[###-------]  27% ( 82\/300) 生成中 (RL前)\r[###-------]  28% ( 83\/300) 生成中 (RL前)\r[###-------]  28% ( 84\/300) 生成中 (RL前)\r[###-------]  28% ( 85\/300) 生成中 (RL前)\r[###-------]  29% ( 86\/300) 生成中 (RL前)\r[###-------]  29% ( 87\/300) 生成中 (RL前)\r[###-------]  29% ( 88\/300) 生成中 (RL前)\r[###-------]  30% ( 89\/300) 生成中 (RL前)\r[###-------]  30% ( 90\/300) 生成中 (RL前)\r[###-------]  30% ( 91\/300) 生成中 (RL前)\r[###-------]  31% ( 92\/300) 生成中 (RL前)\r[###-------]  31% ( 93\/300) 生成中 (RL前)\r[###-------]  31% ( 94\/300) 生成中 (RL前)\r[###-------]  32% ( 95\/300) 生成中 (RL前)\r[###-------]  32% ( 96\/300) 生成中 (RL前)\r[###-------]  32% ( 97\/300) 生成中 (RL前)\r[###-------]  33% ( 98\/300) 生成中 (RL前)\r[###-------]  33% ( 99\/300) 生成中 (RL前)\r[###-------]  33% (100\/300) 生成中 (RL前)\r[###-------]  34% (101\/300) 生成中 (RL前)\r[###-------]  34% (102\/300) 生成中 (RL前)\r[###-------]  34% (103\/300) 生成中 (RL前)\r[###-------]  35% (104\/300) 生成中 (RL前)\r[####------]  35% (105\/300) 生成中 (RL前)\r[####------]  35% (106\/300) 生成中 (RL前)\r[####------]  36% (107\/300) 生成中 (RL前)\r[####------]  36% (108\/300) 生成中 (RL前)\r[####------]  36% (109\/300) 生成中 (RL前)\r[####------]  37% (110\/300) 生成中 (RL前)\r[####------]  37% (111\/300) 生成中 (RL前)\r[####------]  37% (112\/300) 生成中 (RL前)\r[####------]  38% (113\/300) 生成中 (RL前)\r[####------]  38% (114\/300) 生成中 (RL前)\r[####------]  38% (115\/300) 生成中 (RL前)\r[####------]  39% (116\/300) 生成中 (RL前)\r[####------]  39% (117\/300) 生成中 (RL前)\r[####------]  39% (118\/300) 生成中 (RL前)\r[####------]  40% (119\/300) 生成中 (RL前)\r[####------]  40% (120\/300) 生成中 (RL前)\r[####------]  40% (121\/300) 生成中 (RL前)\r[####------]  41% (122\/300) 生成中 (RL前)\r[####------]  41% (123\/300) 生成中 (RL前)\r[####------]  41% (124\/300) 生成中 (RL前)\r[####------]  42% (125\/300) 生成中 (RL前)\r[####------]  42% (126\/300) 生成中 (RL前)\r[####------]  42% (127\/300) 生成中 (RL前)\r[####------]  43% (128\/300) 生成中 (RL前)\r[####------]  43% (129\/300) 生成中 (RL前)\r[####------]  43% (130\/300) 生成中 (RL前)\r[####------]  44% (131\/300) 生成中 (RL前)\r[####------]  44% (132\/300) 生成中 (RL前)\r[####------]  44% (133\/300) 生成中 (RL前)\r[####------]  45% (134\/300) 生成中 (RL前)\r[#####-----]  45% (135\/300) 生成中 (RL前)\r[#####-----]  45% (136\/300) 生成中 (RL前)\r[#####-----]  46% (137\/300) 生成中 (RL前)\r[#####-----]  46% (138\/300) 生成中 (RL前)\r[#####-----]  46% (139\/300) 生成中 (RL前)\r[#####-----]  47% (140\/300) 生成中 (RL前)\r[#####-----]  47% (141\/300) 生成中 (RL前)\r[#####-----]  47% (142\/300) 生成中 (RL前)\r[#####-----]  48% (143\/300) 生成中 (RL前)\r[#####-----]  48% (144\/300) 生成中 (RL前)\r[#####-----]  48% (145\/300) 生成中 (RL前)\r[#####-----]  49% (146\/300) 生成中 (RL前)\r[#####-----]  49% (147\/300) 生成中 (RL前)\r[#####-----]  49% (148\/300) 生成中 (RL前)\r[#####-----]  50% (149\/300) 生成中 (RL前)\r[#####-----]  50% (150\/300) 生成中 (RL前)\r[#####-----]  50% (151\/300) 生成中 (RL前)\r[#####-----]  51% (152\/300) 生成中 (RL前)\r[#####-----]  51% (153\/300) 生成中 (RL前)\r[#####-----]  51% (154\/300) 生成中 (RL前)\r[#####-----]  52% (155\/300) 生成中 (RL前)\r[#####-----]  52% (156\/300) 生成中 (RL前)\r[#####-----]  52% (157\/300) 生成中 (RL前)\r[#####-----]  53% (158\/300) 生成中 (RL前)\r[#####-----]  53% (159\/300) 生成中 (RL前)\r[#####-----]  53% (160\/300) 生成中 (RL前)\r[#####-----]  54% (161\/300) 生成中 (RL前)\r[#####-----]  54% (162\/300) 生成中 (RL前)\r[#####-----]  54% (163\/300) 生成中 (RL前)\r[#####-----]  55% (164\/300) 生成中 (RL前)\r[######----]  55% (165\/300) 生成中 (RL前)\r[######----]  55% (166\/300) 生成中 (RL前)\r[######----]  56% (167\/300) 生成中 (RL前)\r[######----]  56% (168\/300) 生成中 (RL前)\r[######----]  56% (169\/300) 生成中 (RL前)\r[######----]  57% (170\/300) 生成中 (RL前)\r[######----]  57% (171\/300) 生成中 (RL前)\r[######----]  57% (172\/300) 生成中 (RL前)\r[######----]  58% (173\/300) 生成中 (RL前)\r[######----]  58% (174\/300) 生成中 (RL前)\r[######----]  58% (175\/300) 生成中 (RL前)\r[######----]  59% (176\/300) 生成中 (RL前)\r[######----]  59% (177\/300) 生成中 (RL前)\r[######----]  59% (178\/300) 生成中 (RL前)\r[######----]  60% (179\/300) 生成中 (RL前)\r[######----]  60% (180\/300) 生成中 (RL前)\r[######----]  60% (181\/300) 生成中 (RL前)\r[######----]  61% (182\/300) 生成中 (RL前)\r[######----]  61% (183\/300) 生成中 (RL前)\r[######----]  61% (184\/300) 生成中 (RL前)\r[######----]  62% (185\/300) 生成中 (RL前)\r[######----]  62% (186\/300) 生成中 (RL前)\r[######----]  62% (187\/300) 生成中 (RL前)\r[######----]  63% (188\/300) 生成中 (RL前)\r[######----]  63% (189\/300) 生成中 (RL前)\r[######----]  63% (190\/300) 生成中 (RL前)\r[######----]  64% (191\/300) 生成中 (RL前)\r[######----]  64% (192\/300) 生成中 (RL前)\r[######----]  64% (193\/300) 生成中 (RL前)\r[######----]  65% (194\/300) 生成中 (RL前)\r[#######---]  65% (195\/300) 生成中 (RL前)\r[#######---]  65% (196\/300) 生成中 (RL前)\r[#######---]  66% (197\/300) 生成中 (RL前)\r[#######---]  66% (198\/300) 生成中 (RL前)\r[#######---]  66% (199\/300) 生成中 (RL前)\r[#######---]  67% (200\/300) 生成中 (RL前)\r[#######---]  67% (201\/300) 生成中 (RL前)\r[#######---]  67% (202\/300) 生成中 (RL前)\r[#######---]  68% (203\/300) 生成中 (RL前)\r[#######---]  68% (204\/300) 生成中 (RL前)\r[#######---]  68% (205\/300) 生成中 (RL前)\r[#######---]  69% (206\/300) 生成中 (RL前)\r[#######---]  69% (207\/300) 生成中 (RL前)\r[#######---]  69% (208\/300) 生成中 (RL前)\r[#######---]  70% (209\/300) 生成中 (RL前)\r[#######---]  70% (210\/300) 生成中 (RL前)\r[#######---]  70% (211\/300) 生成中 (RL前)\r[#######---]  71% (212\/300) 生成中 (RL前)\r[#######---]  71% (213\/300) 生成中 (RL前)\r[#######---]  71% (214\/300) 生成中 (RL前)\r[#######---]  72% (215\/300) 生成中 (RL前)\r[#######---]  72% (216\/300) 生成中 (RL前)\r[#######---]  72% (217\/300) 生成中 (RL前)\r[#######---]  73% (218\/300) 生成中 (RL前)\r[#######---]  73% (219\/300) 生成中 (RL前)\r[#######---]  73% (220\/300) 生成中 (RL前)\r[#######---]  74% (221\/300) 生成中 (RL前)\r[#######---]  74% (222\/300) 生成中 (RL前)\r[#######---]  74% (223\/300) 生成中 (RL前)\r[#######---]  75% (224\/300) 生成中 (RL前)\r[########--]  75% (225\/300) 生成中 (RL前)\r[########--]  75% (226\/300) 生成中 (RL前)\r[########--]  76% (227\/300) 生成中 (RL前)\r[########--]  76% (228\/300) 生成中 (RL前)\r[########--]  76% (229\/300) 生成中 (RL前)\r[########--]  77% (230\/300) 生成中 (RL前)\r[########--]  77% (231\/300) 生成中 (RL前)\r[########--]  77% (232\/300) 生成中 (RL前)\r[########--]  78% (233\/300) 生成中 (RL前)\r[########--]  78% (234\/300) 生成中 (RL前)\r[########--]  78% (235\/300) 生成中 (RL前)\r[########--]  79% (236\/300) 生成中 (RL前)\r[########--]  79% (237\/300) 生成中 (RL前)\r[########--]  79% (238\/300) 生成中 (RL前)\r[########--]  80% (239\/300) 生成中 (RL前)\r[########--]  80% (240\/300) 生成中 (RL前)\r[########--]  80% (241\/300) 生成中 (RL前)\r[########--]  81% (242\/300) 生成中 (RL前)\r[########--]  81% (243\/300) 生成中 (RL前)\r[########--]  81% (244\/300) 生成中 (RL前)\r[########--]  82% (245\/300) 生成中 (RL前)\r[########--]  82% (246\/300) 生成中 (RL前)\r[########--]  82% (247\/300) 生成中 (RL前)\r[########--]  83% (248\/300) 生成中 (RL前)\r[########--]  83% (249\/300) 生成中 (RL前)\r[########--]  83% (250\/300) 生成中 (RL前)\r[########--]  84% (251\/300) 生成中 (RL前)\r[########--]  84% (252\/300) 生成中 (RL前)\r[########--]  84% (253\/300) 生成中 (RL前)\r[########--]  85% (254\/300) 生成中 (RL前)\r[#########-]  85% (255\/300) 生成中 (RL前)\r[#########-]  85% (256\/300) 生成中 (RL前)\r[#########-]  86% (257\/300) 生成中 (RL前)\r[#########-]  86% (258\/300) 生成中 (RL前)\r[#########-]  86% (259\/300) 生成中 (RL前)\r[#########-]  87% (260\/300) 生成中 (RL前)\r[#########-]  87% (261\/300) 生成中 (RL前)\r[#########-]  87% (262\/300) 生成中 (RL前)\r[#########-]  88% (263\/300) 生成中 (RL前)\r[#########-]  88% (264\/300) 生成中 (RL前)\r[#########-]  88% (265\/300) 生成中 (RL前)\r[#########-]  89% (266\/300) 生成中 (RL前)\r[#########-]  89% (267\/300) 生成中 (RL前)\r[#########-]  89% (268\/300) 生成中 (RL前)\r[#########-]  90% (269\/300) 生成中 (RL前)\r[#########-]  90% (270\/300) 生成中 (RL前)\r[#########-]  90% (271\/300) 生成中 (RL前)\r[#########-]  91% (272\/300) 生成中 (RL前)\r[#########-]  91% (273\/300) 生成中 (RL前)\r[#########-]  91% (274\/300) 生成中 (RL前)\r[#########-]  92% (275\/300) 生成中 (RL前)\r[#########-]  92% (276\/300) 生成中 (RL前)\r[#########-]  92% (277\/300) 生成中 (RL前)\r[#########-]  93% (278\/300) 生成中 (RL前)\r[#########-]  93% (279\/300) 生成中 (RL前)\r[#########-]  93% (280\/300) 生成中 (RL前)\r[#########-]  94% (281\/300) 生成中 (RL前)\r[#########-]  94% (282\/300) 生成中 (RL前)\r[#########-]  94% (283\/300) 生成中 (RL前)\r[#########-]  95% (284\/300) 生成中 (RL前)\r[##########]  95% (285\/300) 生成中 (RL前)\r[##########]  95% (286\/300) 生成中 (RL前)\r[##########]  96% (287\/300) 生成中 (RL前)\r[##########]  96% (288\/300) 生成中 (RL前)\r[##########]  96% (289\/300) 生成中 (RL前)\r[##########]  97% (290\/300) 生成中 (RL前)\r[##########]  97% (291\/300) 生成中 (RL前)\r[##########]  97% (292\/300) 生成中 (RL前)\r[##########]  98% (293\/300) 生成中 (RL前)\r[##########]  98% (294\/300) 生成中 (RL前)\r[##########]  98% (295\/300) 生成中 (RL前)\r[##########]  99% (296\/300) 生成中 (RL前)\r[##########]  99% (297\/300) 生成中 (RL前)\r[##########]  99% (298\/300) 生成中 (RL前)\r[##########] 100% (299\/300) 生成中 (RL前)\r[##########] 100% (300\/300) 生成中 (RL前)\n","truncated":false}}
%---
%[output:2952c933]
%   data: {"dataType":"text","outputData":{"text":"[12:37:58][INFO]  生成SMILESのサンプル（先頭8筆）:\n","truncated":false}}
%---
%[output:6a8f687a]
%   data: {"dataType":"text","outputData":{"text":"[12:37:58][INFO]    [  1] CCCOCCOC((CCCCCC1CCCO1CHC=)C=C)CCCCC((CCCC1CCCCCC1(NCCC4CC)CCCCN1O)CCC)C2C=O=Cl(COOCC=H1)HCCC1C=1241\n[12:37:58][INFO]    [  2] C2CCCCCCCCC2C(CC(HC[CCC)C)@COCCCNCNCHCCCCCCCNCCCCCOCCCCCCNCNCCCCCCCOCNCHCCCCCNOCCCC@HSCOOCCO]CC(C)[\n[12:37:58][INFO]    [  3] CCC(1CCCC12)2C=O(H)[CCNCCCCCOCCCOCNOOCCOOCCNCC]C(C3)C(CCC(CCCC2=CNCO2CCC)CNCCCNC2[C)CCCCC-CCCOC]23[\n[12:37:58][INFO]    [  4] Br=H2CN(CC(C1213OC)NCOOC12ONC)COCC3C2[CCCCCCCNCCNC@COCCCCCC@CCCNCCCCOCCCC]CCCCCCCCCC=CCOC(NCOOCCC)12\n[12:37:58][INFO]    [  5] CC(=(CO=)CC)CCNCCC=(C)1CCCOCCNC=C1CCCCC=C(CCCOCNOCC(2CC1(CCC(CCCCCCCCCO(C5CCCC(1CCCC=CC1C))))))125=\n[12:37:58][INFO]    [  6] CCNO(C3C3CCC((ONCO(C))CCCCCCCCCC=C(C)CC=CCCCC)1HCCC1)(C(CC(=CC(3)CCC)C22(CCC(CC(CCCC(C1(C)))))))13C\n[12:37:58][INFO]    [  7] O((NOCSCC(CCCCCC1CC2OOCNC(C(C1C)(CC(C)CC(O((C)CC((C[NCCC)CCCCNCCCCC)]CN1=CCl))COC=C1C1CCCOCC)))))12(\n[12:37:58][INFO]    [  8] C(C(CCC)CCC2C(CC(COCCC)((=CCCCC[C)C)CC]C=CCNC(2)C(C32CCC))(C(H(CS(CCCCNNCN(C(C(C(CN)1)31C())))))))2\n","truncated":false}}
%---
%[output:1afede67]
%   data: {"dataType":"text","outputData":{"text":"[12:37:58][INFO]  --- R05 | Section 9: Validity, Uniqueness, Novelty, and Property Analysis  [Research L4] ---\n","truncated":false}}
%---
%[output:0739813e]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   0% (  1\/300) 検証中 (生成)\r[----------]   1% (  2\/300) 検証中 (生成)\r[----------]   1% (  3\/300) 検証中 (生成)\r[----------]   1% (  4\/300) 検証中 (生成)\r[----------]   2% (  5\/300) 検証中 (生成)\r[----------]   2% (  6\/300) 検証中 (生成)\r[----------]   2% (  7\/300) 検証中 (生成)\r[----------]   3% (  8\/300) 検証中 (生成)\r[----------]   3% (  9\/300) 検証中 (生成)\r[----------]   3% ( 10\/300) 検証中 (生成)\r[----------]   4% ( 11\/300) 検証中 (生成)\r[----------]   4% ( 12\/300) 検証中 (生成)\r[----------]   4% ( 13\/300) 検証中 (生成)\r[----------]   5% ( 14\/300) 検証中 (生成)\r[#---------]   5% ( 15\/300) 検証中 (生成)\r[#---------]   5% ( 16\/300) 検証中 (生成)\r[#---------]   6% ( 17\/300) 検証中 (生成)\r[#---------]   6% ( 18\/300) 検証中 (生成)\r[#---------]   6% ( 19\/300) 検証中 (生成)\r[#---------]   7% ( 20\/300) 検証中 (生成)\r[#---------]   7% ( 21\/300) 検証中 (生成)\r[#---------]   7% ( 22\/300) 検証中 (生成)\r[#---------]   8% ( 23\/300) 検証中 (生成)\r[#---------]   8% ( 24\/300) 検証中 (生成)\r[#---------]   8% ( 25\/300) 検証中 (生成)\r[#---------]   9% ( 26\/300) 検証中 (生成)\r[#---------]   9% ( 27\/300) 検証中 (生成)\r[#---------]   9% ( 28\/300) 検証中 (生成)\r[#---------]  10% ( 29\/300) 検証中 (生成)\r[#---------]  10% ( 30\/300) 検証中 (生成)\r[#---------]  10% ( 31\/300) 検証中 (生成)\r[#---------]  11% ( 32\/300) 検証中 (生成)\r[#---------]  11% ( 33\/300) 検証中 (生成)\r[#---------]  11% ( 34\/300) 検証中 (生成)\r[#---------]  12% ( 35\/300) 検証中 (生成)\r[#---------]  12% ( 36\/300) 検証中 (生成)\r[#---------]  12% ( 37\/300) 検証中 (生成)\r[#---------]  13% ( 38\/300) 検証中 (生成)\r[#---------]  13% ( 39\/300) 検証中 (生成)\r[#---------]  13% ( 40\/300) 検証中 (生成)\r[#---------]  14% ( 41\/300) 検証中 (生成)\r[#---------]  14% ( 42\/300) 検証中 (生成)\r[#---------]  14% ( 43\/300) 検証中 (生成)\r[#---------]  15% ( 44\/300) 検証中 (生成)\r[##--------]  15% ( 45\/300) 検証中 (生成)\r[##--------]  15% ( 46\/300) 検証中 (生成)\r[##--------]  16% ( 47\/300) 検証中 (生成)\r[##--------]  16% ( 48\/300) 検証中 (生成)\r[##--------]  16% ( 49\/300) 検証中 (生成)\r[##--------]  17% ( 50\/300) 検証中 (生成)\r[##--------]  17% ( 51\/300) 検証中 (生成)\r[##--------]  17% ( 52\/300) 検証中 (生成)\r[##--------]  18% ( 53\/300) 検証中 (生成)\r[##--------]  18% ( 54\/300) 検証中 (生成)\r[##--------]  18% ( 55\/300) 検証中 (生成)\r[##--------]  19% ( 56\/300) 検証中 (生成)\r[##--------]  19% ( 57\/300) 検証中 (生成)\r[##--------]  19% ( 58\/300) 検証中 (生成)\r[##--------]  20% ( 59\/300) 検証中 (生成)\r[##--------]  20% ( 60\/300) 検証中 (生成)\r[##--------]  20% ( 61\/300) 検証中 (生成)\r[##--------]  21% ( 62\/300) 検証中 (生成)\r[##--------]  21% ( 63\/300) 検証中 (生成)\r[##--------]  21% ( 64\/300) 検証中 (生成)\r[##--------]  22% ( 65\/300) 検証中 (生成)\r[##--------]  22% ( 66\/300) 検証中 (生成)\r[##--------]  22% ( 67\/300) 検証中 (生成)\r[##--------]  23% ( 68\/300) 検証中 (生成)\r[##--------]  23% ( 69\/300) 検証中 (生成)\r[##--------]  23% ( 70\/300) 検証中 (生成)\r[##--------]  24% ( 71\/300) 検証中 (生成)\r[##--------]  24% ( 72\/300) 検証中 (生成)\r[##--------]  24% ( 73\/300) 検証中 (生成)\r[##--------]  25% ( 74\/300) 検証中 (生成)\r[###-------]  25% ( 75\/300) 検証中 (生成)\r[###-------]  25% ( 76\/300) 検証中 (生成)\r[###-------]  26% ( 77\/300) 検証中 (生成)\r[###-------]  26% ( 78\/300) 検証中 (生成)\r[###-------]  26% ( 79\/300) 検証中 (生成)\r[###-------]  27% ( 80\/300) 検証中 (生成)\r[###-------]  27% ( 81\/300) 検証中 (生成)\r[###-------]  27% ( 82\/300) 検証中 (生成)\r[###-------]  28% ( 83\/300) 検証中 (生成)\r[###-------]  28% ( 84\/300) 検証中 (生成)\r[###-------]  28% ( 85\/300) 検証中 (生成)\r[###-------]  29% ( 86\/300) 検証中 (生成)\r[###-------]  29% ( 87\/300) 検証中 (生成)\r[###-------]  29% ( 88\/300) 検証中 (生成)\r[###-------]  30% ( 89\/300) 検証中 (生成)\r[###-------]  30% ( 90\/300) 検証中 (生成)\r[###-------]  30% ( 91\/300) 検証中 (生成)\r[###-------]  31% ( 92\/300) 検証中 (生成)\r[###-------]  31% ( 93\/300) 検証中 (生成)\r[###-------]  31% ( 94\/300) 検証中 (生成)\r[###-------]  32% ( 95\/300) 検証中 (生成)\r[###-------]  32% ( 96\/300) 検証中 (生成)\r[###-------]  32% ( 97\/300) 検証中 (生成)\r[###-------]  33% ( 98\/300) 検証中 (生成)\r[###-------]  33% ( 99\/300) 検証中 (生成)\r[###-------]  33% (100\/300) 検証中 (生成)\r[###-------]  34% (101\/300) 検証中 (生成)\r[###-------]  34% (102\/300) 検証中 (生成)\r[###-------]  34% (103\/300) 検証中 (生成)\r[###-------]  35% (104\/300) 検証中 (生成)\r[####------]  35% (105\/300) 検証中 (生成)\r[####------]  35% (106\/300) 検証中 (生成)\r[####------]  36% (107\/300) 検証中 (生成)\r[####------]  36% (108\/300) 検証中 (生成)\r[####------]  36% (109\/300) 検証中 (生成)\r[####------]  37% (110\/300) 検証中 (生成)\r[####------]  37% (111\/300) 検証中 (生成)\r[####------]  37% (112\/300) 検証中 (生成)\r[####------]  38% (113\/300) 検証中 (生成)\r[####------]  38% (114\/300) 検証中 (生成)\r[####------]  38% (115\/300) 検証中 (生成)\r[####------]  39% (116\/300) 検証中 (生成)\r[####------]  39% (117\/300) 検証中 (生成)\r[####------]  39% (118\/300) 検証中 (生成)\r[####------]  40% (119\/300) 検証中 (生成)\r[####------]  40% (120\/300) 検証中 (生成)\r[####------]  40% (121\/300) 検証中 (生成)\r[####------]  41% (122\/300) 検証中 (生成)\r[####------]  41% (123\/300) 検証中 (生成)\r[####------]  41% (124\/300) 検証中 (生成)\r[####------]  42% (125\/300) 検証中 (生成)\r[####------]  42% (126\/300) 検証中 (生成)\r[####------]  42% (127\/300) 検証中 (生成)\r[####------]  43% (128\/300) 検証中 (生成)\r[####------]  43% (129\/300) 検証中 (生成)\r[####------]  43% (130\/300) 検証中 (生成)\r[####------]  44% (131\/300) 検証中 (生成)\r[####------]  44% (132\/300) 検証中 (生成)\r[####------]  44% (133\/300) 検証中 (生成)\r[####------]  45% (134\/300) 検証中 (生成)\r[#####-----]  45% (135\/300) 検証中 (生成)\r[#####-----]  45% (136\/300) 検証中 (生成)\r[#####-----]  46% (137\/300) 検証中 (生成)\r[#####-----]  46% (138\/300) 検証中 (生成)\r[#####-----]  46% (139\/300) 検証中 (生成)\r[#####-----]  47% (140\/300) 検証中 (生成)\r[#####-----]  47% (141\/300) 検証中 (生成)\r[#####-----]  47% (142\/300) 検証中 (生成)\r[#####-----]  48% (143\/300) 検証中 (生成)\r[#####-----]  48% (144\/300) 検証中 (生成)\r[#####-----]  48% (145\/300) 検証中 (生成)\r[#####-----]  49% (146\/300) 検証中 (生成)\r[#####-----]  49% (147\/300) 検証中 (生成)\r[#####-----]  49% (148\/300) 検証中 (生成)\r[#####-----]  50% (149\/300) 検証中 (生成)\r[#####-----]  50% (150\/300) 検証中 (生成)\r[#####-----]  50% (151\/300) 検証中 (生成)\r[#####-----]  51% (152\/300) 検証中 (生成)\r[#####-----]  51% (153\/300) 検証中 (生成)\r[#####-----]  51% (154\/300) 検証中 (生成)\r[#####-----]  52% (155\/300) 検証中 (生成)\r[#####-----]  52% (156\/300) 検証中 (生成)\r[#####-----]  52% (157\/300) 検証中 (生成)\r[#####-----]  53% (158\/300) 検証中 (生成)\r[#####-----]  53% (159\/300) 検証中 (生成)\r[#####-----]  53% (160\/300) 検証中 (生成)\r[#####-----]  54% (161\/300) 検証中 (生成)\r[#####-----]  54% (162\/300) 検証中 (生成)\r[#####-----]  54% (163\/300) 検証中 (生成)\r[#####-----]  55% (164\/300) 検証中 (生成)\r[######----]  55% (165\/300) 検証中 (生成)\r[######----]  55% (166\/300) 検証中 (生成)\r[######----]  56% (167\/300) 検証中 (生成)\r[######----]  56% (168\/300) 検証中 (生成)\r[######----]  56% (169\/300) 検証中 (生成)\r[######----]  57% (170\/300) 検証中 (生成)\r[######----]  57% (171\/300) 検証中 (生成)\r[######----]  57% (172\/300) 検証中 (生成)\r[######----]  58% (173\/300) 検証中 (生成)\r[######----]  58% (174\/300) 検証中 (生成)\r[######----]  58% (175\/300) 検証中 (生成)\r[######----]  59% (176\/300) 検証中 (生成)\r[######----]  59% (177\/300) 検証中 (生成)\r[######----]  59% (178\/300) 検証中 (生成)\r[######----]  60% (179\/300) 検証中 (生成)\r[######----]  60% (180\/300) 検証中 (生成)\r[######----]  60% (181\/300) 検証中 (生成)\r[######----]  61% (182\/300) 検証中 (生成)\r[######----]  61% (183\/300) 検証中 (生成)\r[######----]  61% (184\/300) 検証中 (生成)\r[######----]  62% (185\/300) 検証中 (生成)\r[######----]  62% (186\/300) 検証中 (生成)\r[######----]  62% (187\/300) 検証中 (生成)\r[######----]  63% (188\/300) 検証中 (生成)\r[######----]  63% (189\/300) 検証中 (生成)\r[######----]  63% (190\/300) 検証中 (生成)\r[######----]  64% (191\/300) 検証中 (生成)\r[######----]  64% (192\/300) 検証中 (生成)\r[######----]  64% (193\/300) 検証中 (生成)\r[######----]  65% (194\/300) 検証中 (生成)\r[#######---]  65% (195\/300) 検証中 (生成)\r[#######---]  65% (196\/300) 検証中 (生成)\r[#######---]  66% (197\/300) 検証中 (生成)\r[#######---]  66% (198\/300) 検証中 (生成)\r[#######---]  66% (199\/300) 検証中 (生成)\r[#######---]  67% (200\/300) 検証中 (生成)\r[#######---]  67% (201\/300) 検証中 (生成)\r[#######---]  67% (202\/300) 検証中 (生成)\r[#######---]  68% (203\/300) 検証中 (生成)\r[#######---]  68% (204\/300) 検証中 (生成)\r[#######---]  68% (205\/300) 検証中 (生成)\r[#######---]  69% (206\/300) 検証中 (生成)\r[#######---]  69% (207\/300) 検証中 (生成)\r[#######---]  69% (208\/300) 検証中 (生成)\r[#######---]  70% (209\/300) 検証中 (生成)\r[#######---]  70% (210\/300) 検証中 (生成)\r[#######---]  70% (211\/300) 検証中 (生成)\r[#######---]  71% (212\/300) 検証中 (生成)\r[#######---]  71% (213\/300) 検証中 (生成)\r[#######---]  71% (214\/300) 検証中 (生成)\r[#######---]  72% (215\/300) 検証中 (生成)\r[#######---]  72% (216\/300) 検証中 (生成)\r[#######---]  72% (217\/300) 検証中 (生成)\r[#######---]  73% (218\/300) 検証中 (生成)\r[#######---]  73% (219\/300) 検証中 (生成)\r[#######---]  73% (220\/300) 検証中 (生成)\r[#######---]  74% (221\/300) 検証中 (生成)\r[#######---]  74% (222\/300) 検証中 (生成)\r[#######---]  74% (223\/300) 検証中 (生成)\r[#######---]  75% (224\/300) 検証中 (生成)\r[########--]  75% (225\/300) 検証中 (生成)\r[########--]  75% (226\/300) 検証中 (生成)\r[########--]  76% (227\/300) 検証中 (生成)\r[########--]  76% (228\/300) 検証中 (生成)\r[########--]  76% (229\/300) 検証中 (生成)\r[########--]  77% (230\/300) 検証中 (生成)\r[########--]  77% (231\/300) 検証中 (生成)\r[########--]  77% (232\/300) 検証中 (生成)\r[########--]  78% (233\/300) 検証中 (生成)\r[########--]  78% (234\/300) 検証中 (生成)\r[########--]  78% (235\/300) 検証中 (生成)\r[########--]  79% (236\/300) 検証中 (生成)\r[########--]  79% (237\/300) 検証中 (生成)\r[########--]  79% (238\/300) 検証中 (生成)\r[########--]  80% (239\/300) 検証中 (生成)\r[########--]  80% (240\/300) 検証中 (生成)\r[########--]  80% (241\/300) 検証中 (生成)\r[########--]  81% (242\/300) 検証中 (生成)\r[########--]  81% (243\/300) 検証中 (生成)\r[########--]  81% (244\/300) 検証中 (生成)\r[########--]  82% (245\/300) 検証中 (生成)\r[########--]  82% (246\/300) 検証中 (生成)\r[########--]  82% (247\/300) 検証中 (生成)\r[########--]  83% (248\/300) 検証中 (生成)\r[########--]  83% (249\/300) 検証中 (生成)\r[########--]  83% (250\/300) 検証中 (生成)\r[########--]  84% (251\/300) 検証中 (生成)\r[########--]  84% (252\/300) 検証中 (生成)\r[########--]  84% (253\/300) 検証中 (生成)\r[########--]  85% (254\/300) 検証中 (生成)\r[#########-]  85% (255\/300) 検証中 (生成)\r[#########-]  85% (256\/300) 検証中 (生成)\r[#########-]  86% (257\/300) 検証中 (生成)\r[#########-]  86% (258\/300) 検証中 (生成)\r[#########-]  86% (259\/300) 検証中 (生成)\r[#########-]  87% (260\/300) 検証中 (生成)\r[#########-]  87% (261\/300) 検証中 (生成)\r[#########-]  87% (262\/300) 検証中 (生成)\r[#########-]  88% (263\/300) 検証中 (生成)\r[#########-]  88% (264\/300) 検証中 (生成)\r[#########-]  88% (265\/300) 検証中 (生成)\r[#########-]  89% (266\/300) 検証中 (生成)\r[#########-]  89% (267\/300) 検証中 (生成)\r[#########-]  89% (268\/300) 検証中 (生成)\r[#########-]  90% (269\/300) 検証中 (生成)\r[#########-]  90% (270\/300) 検証中 (生成)\r[#########-]  90% (271\/300) 検証中 (生成)\r[#########-]  91% (272\/300) 検証中 (生成)\r[#########-]  91% (273\/300) 検証中 (生成)\r[#########-]  91% (274\/300) 検証中 (生成)\r[#########-]  92% (275\/300) 検証中 (生成)\r[#########-]  92% (276\/300) 検証中 (生成)\r[#########-]  92% (277\/300) 検証中 (生成)\r[#########-]  93% (278\/300) 検証中 (生成)\r[#########-]  93% (279\/300) 検証中 (生成)\r[#########-]  93% (280\/300) 検証中 (生成)\r[#########-]  94% (281\/300) 検証中 (生成)\r[#########-]  94% (282\/300) 検証中 (生成)\r[#########-]  94% (283\/300) 検証中 (生成)\r[#########-]  95% (284\/300) 検証中 (生成)\r[##########]  95% (285\/300) 検証中 (生成)\r[##########]  95% (286\/300) 検証中 (生成)\r[##########]  96% (287\/300) 検証中 (生成)\r[##########]  96% (288\/300) 検証中 (生成)\r[##########]  96% (289\/300) 検証中 (生成)\r[##########]  97% (290\/300) 検証中 (生成)\r[##########]  97% (291\/300) 検証中 (生成)\r[##########]  97% (292\/300) 検証中 (生成)\r[##########]  98% (293\/300) 検証中 (生成)\r[##########]  98% (294\/300) 検証中 (生成)\r[##########]  98% (295\/300) 検証中 (生成)\r[##########]  99% (296\/300) 検証中 (生成)\r[##########]  99% (297\/300) 検証中 (生成)\r[##########]  99% (298\/300) 検証中 (生成)\r[##########] 100% (299\/300) 検証中 (生成)\r[##########] 100% (300\/300) 検証中 (生成)\n","truncated":false}}
%---
%[output:86edf935]
%   data: {"dataType":"text","outputData":{"text":"[12:38:02][INFO]  RL前生成 -- 合計 300\n","truncated":false}}
%---
%[output:280d883f]
%   data: {"dataType":"text","outputData":{"text":"[12:38:02][INFO]    有効性:    16\/300  (5.3%)\n","truncated":false}}
%---
%[output:56f5c080]
%   data: {"dataType":"text","outputData":{"text":"[12:38:02][INFO]    多様性:  11\/16  (68.8%)\n","truncated":false}}
%---
%[output:3820efb1]
%   data: {"dataType":"text","outputData":{"text":"[12:38:02][INFO]    新規性:     16\/16  (100.0%)\n","truncated":false}}
%---
%[output:8f7ef563]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aeydb4xdaX3fH88de2bM2piFwTtkIZaBsgtEGFaNF6X1pvui2mZpu0qaRGM3YDWFNGoVipBZOZVKRFyhdlI2qOmLiJYKoiClL\/oilFeViITUCIdoF1pB0JIYklniQaaysqzt8ezsTO\/nzPzGz5x5zp977rn3POec72q\/9\/c8v+f3\/Ps855z5zXjunZlt\/ScCIiACIiACIiACLSMw4\/SfCIiACIiACIjAiAQU3jQBJTBNn4DmFwEREAEREAERGJmAEpiRkamDCIiACDRPQCsQgb4TUALT9ytA+xcBERABERCBFhJQAtPCQ9OSRaB5AlqBCIiACDRLQAlMs\/w1ew0ETp8+XcMozqXHSddrmaSBQYr2UdRedsmhcUK+rPGKYovas8Y1f9X+VfvZvGbrGsfGy7NZc43qz5tDbSLQNAElME2fgOYfiYA9gEfqVDH42rVrB5KaikNV6sZeffmD4PfrVs7yW\/sk7CTnrDp21X6T4MOYrIfrifI0xFzM6c9FHb\/vszJ+2q0uKwJtIKAEpg2npDXWRoCHdJaYJN1mPuy0xRcVX1nzs+a8Nsag3eKwvqwt7cPfJcGBPWbtibaQiA\/5fR8xWSKOubPa6\/AzR1qM6\/vSdWvDj1gjPsqSCLSBgBKYSqekTk0S4CHri7X4db9MW1o8qEMiLuTHR9s05e\/BL4+yBvqF1o7PF2P6dcr4RhFzEY9FVjaLLy3aEH4sCpXxIWunbMKXFm1V9kCftBg77QvViRtFrDGk0BjEhfy+L7Smsj5\/HJVFoE0ElMC06bR6vlYe5KGHMlhCfny0tVGsPaRR9kJ\/mNEHS50yom4K1fGVEWMwLiIeiygjK2OR76OcFjGMiSj7ItavU8Y3iujD2GX6EEc8sZSxo4p+Nka6L\/60iE\/Hla3TN6Ss\/sSm21hPyJ+OU10EKhOosaMSmBphaqjuEWjyYc7cvqrQtS9I2HR\/fAg\/FlGuQ6x7nPGq9i0zL2MTV8c+6x5j3LXR35e\/vlj37K9RZREYhYASmFFoKbYxAjx8eTDXsQDG8lXHmJMYg\/36qnsOY8C4fpl6WbG+UKz5GdfKobiQb9R4G2OUuZiDeOubtrQRk\/ar3noC2kCHCCiB6dBhdnkrdX4xYSyTzwwfX7jMRxmf1UOWmCI\/Mb5C8SGf34dyKKbIRz\/bA2U\/Hj\/Ch0WUfaX7+G2jlhkrNEfIN87YzFMkxmde4ij7Mh\/WRLuVfYu\/TjE266o6Jv19VR1H\/USgDQSUwLThlLTGPQL+w9nKNFrZt\/gnLb7YMKc\/D3X8+KxM3YSPtiJZvNmi+HS7zYNF6fYydeYuE2cxzIOoY0ftTz9fjGHCb2UsdZM\/D2UT7VY2i8+Ez8pYxjUf1kSblc3iG1leB+ZKi7G9kJGL9Pc18gDqIAItIqAEpkWHpaU65z+crQwXK\/sWf1XxhYWxqvbP6zepcdNzMg\/Cj0WUTewRUcciyqOIPib6MQfCh8WH0nV8ZcQYJuKtjKVep6quseoa2IOvquOonwj0lYASmL6evPYdJMAXlDq\/kNl4jGkKThxwWrzZQEiui35+wOnTp\/eqrAvtOYYF6mhYLP0\/8Sa\/Ez6\/3kSZ\/Y+yjlFiJ7Ef5mfN44xNf1\/jjKW+IhA7ASUwsZ+Q1jcRAvaQ54uGPwF+fFjz+2Xz+daPJ5Z6uh2fiRi\/Pa9sffJiqraxDsanP5Y65brFuIxf97htGI99s\/9prZX5fI06L2ul\/6j9FC8CTRBQAtME9b7O2fC+\/YczD2nkLyndTt1vr1KuY4z0vIyZXns6JlT3+4TGoB1\/qG9VH+Mxrt8\/5PPb6yhPY4461jnNMdLnMM25NZcITIKAEphJUNWYrSLAFzuUfsBTx19mMxaL9eOpM4YvfH7MuOWs8bL8rCWrDT\/ttia\/bL6ylr6MVza+rrhJz8v4qOx6YVA2PiuW\/iGVXUOZOMZn\/jKxihGBGAj0KYGJgbfWUJEAD9csMWRWG37aQ6IN8dBGoZgs\/yixjOEr1DfLx\/qQtVNmLKtXsUX9\/Xa\/POpcfl\/WbfL9eWNavFlirWwWn8l8ofGtDRtqtzHM5sXQZrL4Iks8c1scdSunbbqNepbSfa3OXMjqvsWP0j7m8H0qi0DsBJTAxH5CWl9CgIdrVSUDDF\/oPzR7\/1NHe46MQpmYjK5juZnXF4NRx2Yp1B7y+f2L2v3YvHLeOLSZssag3W+jXqRQvO+zsj+O+Uax9B8lPhRbxxihcc3nj0\/ZZO1mzY\/1fVaWFYGDBOL0KIGJ81y0KhEQAREQAREQgRwCSmBy4KhJBERABESgeQJagQiECCiBCVGRTwREQAREQAREIGoCSmCiPh4tTgREoHkCWoEIiECMBJTAxHgqWpMIiIAIiIAIiEAuASUwuXjUKALNE9AKREAEREAEDhJQAnOQiTwiIAIiIAIiIAKRE1ACE\/kBNb88rUAEREAEREAE4iOgBCa+M9GKREAEREAEREAECghEn8AUrF\/NIiACIiACIiACPSSgBKaHhz7NLYf+5soo86f7+32z2rL8fl+VRaBPBOq6JxjHV4gh7b7f6mlLDD5E2Zf5sFkKxeMj3reUfVm77+toufPbUgLT+SNuboM8KPy\/t8JKqOOnXCTiiM+LIyatvHi1iYAIjEeAe9LEveePRp023xcqE4eIRekY30c5LYtnjFDZfCHLWH6\/UIx87SCgBKYd59S6VfKA4EERWjh+2kNt5qOdOKtnWWLSyoqVXwREYIoEvKm4n72qs3vWfNZu1vzEpX3U8VuMWd9HDH6sibrULQJKYLp1nlHshgeG\/zAJLYp24kJtRT76IeKwafl+ypIIiECYgH\/v+BG+n7LfllUmjvs61J72E+vL+hCH3+qU8VGnjKVuZeq+8NOO8GNN1E34iLW6bDsJKIFp57lFvWoeDiyQB0SWaM+Loz3UFz\/9UNkycVLvCGjDBQS4v7iPTNTpgjUfdcpYE+2mdJvF5Fn6hGR9aEuXmQ8\/ljbKvqWMzE9Z6j4BJTDdP+PGdsjDBLEArIm6L\/P7lna\/bmX8vnigIXxYRFkSARGoToD7CIVGsHsRG2oP+fyxKKcV6mM+Ym0uLHVrC1naEW1YRFnqHgElMN07017tiAcaYtNYRLlxaQEi0GIC3EemstsgPitZoM0fh7rJ91P2x7Ay1pSOoe7LH9cv+zGMRZvvU7l9BJTAtO\/MWrXiST8oGB8BBYsoSyIgAtUJcB+Zqo+S3dPGxmZHueSXfWkn2TBZHSv1m4ASmG6efxS74uHEQ2dSi2FsE3NYGUtdEgERuEeA+9GEl\/vE6ljq+BFlE234yog+fjxlfOm++Ex+W1a8HzNueRpzjLtG9S9HQAlMOU6KGpFA6CGBD\/HgyhuOmKJ2YnwR79etjF8Sgb4T4J7zZTyyfHb\/YInx462cZYmnn98equNDflxWmThTVgx+i8Fm1VkfbVL7CUwmgWmICxetKbSEUJv5zIb6yTc6gdBDAh8qGo0YlBVHW1lljSF\/ewjYvYkNrRo\/8tuo+\/LbVC4m4N9fxdEHI+iP17fpMnUTsYg61he+tPx2yrSbpRyStWOlbhDoTALDw8q\/aKn7R0Td2in7bebH+n6VRUAEmiXAvcp9aaLur4h6Vpv5sX4flUUgZgJaW3kCnUlgirac9xDjIYiKxlC7CIhAewhwT6P2rFgrFQERGIVAbxIYg8IDLZ3MUEe0WZxvX3jhBYc2NzedJAZdvQb8a74tZe7brLXShnRfj3LPjh7Ls9HU1Xuj7fvKukfa7u9dApN+oFHPO0RuzEuXLrlz5865K1euuNXV1X367ne\/6775zW86bLqtS3X2p33uP\/u2n2\/6TG\/evJl3K0TdRpLi38t+ObTwovu66tmmmVYdJ8Z+ob197Wtfc7\/2y+9Pno88I3\/+53\/e4Ytx\/XlrCu0tL75Nbezte9\/7XvLNd+heaLOvNwkMD7jQQWX5LZYH3dWrV93Kyoq7ePGiW1pa2qfXve51bm5ubp8vHdOFuva5\/9y7eKbHjh2zy74xW2Vi7uF0woIvb6yi+7rq+Xb5Pgnt7e7du+7r3\/me+\/gT73Yfeu\/b3De+8Q23uLjYuudhaG9Vr4HY+rG3l19+Oe92aG3bTGtXnlo4DzAeWibqFoKPOhZRtjbK+BBl86ft2bNn3alTp9z8\/Pw+LSwsJAlM2t+1uva5\/9y7cL7pM52dnU1f9o3XuSe5N03UbVH4\/LJfJ446omxxaZt1X1c93zTTquPE2C9rbzB95I2vc4hyjGsvWlPW3or6taGdvcV4b3OtjKvOJDCA4EFlom7CRxmLKPvCh3yfyn0koD3HSIB70+SvDx91rIm6KeSzNlkREIH2E+hUAtP+49AOREAEREAEREAEyhBQAlOG0pRiNI0IiIAIiIAIiEA5AkpgynFSlAiIgAiIgAiIQEQEvAQmolVpKSIgAiIgAiIgAiKQQ0AJTA4cNYmACIiACIhAIQEFNEJACUwj2DWpCIiACIiACIjAOASUwIxDT32jJMCHlFXV2tqaQ1X7x9wvysPSouog0JsxJnV\/cc+jSY0\/6XF7cwGkNqoEJgVE1XYT4EFhf\/qBjzYfVY8\/\/ri7cOGCw47aN\/b45eXl5G96tfuEtfq+Ehj33s67P7nf23zf9\/XeVgLT16dBR\/fNQ87+9MMXvvAF1zb5x8LaqWNNft0vh9rNh\/3whz\/s4EKf2qUBRWAKBHRvu+DzrM\/3thKYKdx4mmL6BPiI+EcffdQ9+OCDUYs1+rJPj8Xihxz2\/PnzDuvXicHvi3arE2+CB22SCLSdANcy17Xu7UeTZwI82n6mVdevBKYqOfWLhUDmOviObZx\/Tsr7kXNdbT\/1Mz+77591+Ns9psyNDRtIXojDoqHLpS0+SQS6SED3dhdPdfQ9KYEZnZl6tIQADzn+2eSxDz7tnrz8THR6z1MfcNe\/\/fV9NElCTPsaUhVLXrDWZGWz5pcVga4R0L3dtROtth8lMNW43eulUvQEHnjojFuKUQ+fOcCO5MN0oDHlIM53kfhQN0tZEoEuE9C93eXTLd6bEphiRooQgakRIPkw5U1KDO1mKVtCYxafJAIiEAcB7lVT3oqIod0sZbunzeLrgsbdgxKYcQmqvwjUSIAHlClvWGJoN8vDDuHDIsqSCIhAHAS4V015KyKGdrPcywgfFlGWnFMCo6ug8wRe+uGa+1GEygIfekCFfOn+9sAzm25XXQS6RmC8e3tyz4UszqH7OORL97d72my6va91JTB9Pfke7Ju3WfIWwy998iPuDz66HJ1YF+tjnf5x2EMKm\/VwM79ZPxYfdX9MlUWgSwS4Z7h3uId0b3fpZEfbixKY0XgpukUEeMitrKwEP\/yJD3eLQazPR0ry4ctvo0wbFoXK5jNLnBQnAa2qOgHd29XZdamnEpgunab2EiTAwy5mpRft\/\/TEL6fjQnWLNxuKkU8EukIg5vuataU5+\/elX07HheoWbzYU0zefEpi+nXiP9stnYwA4EQAAEABJREFURcT+QXa\/+L4n9n2QXV3HU\/wTmLpm0jgiMH0CurenzzzGGZXAxHgqWlMtBHjI8UF2H3\/i3e53f+GnotOH3vs297VvPR\/cK99lIRqxvvAh32dl309ZEoEuEtC93cVTHX1PSmBGZ6YeNRCY5hCPvPF1LlalOZCI8NMTE+1WNovPZD6z+P0ydUkEukog1vuadaWZ695OExm\/rgRmfIbJCHxHgJKKXkSgIgGSj1G68lBE6T4hXzpGdREQgekR0L1dP+ueJjD1glxbW3OXL192\/IG\/5eXlifxOQ70r1mgxEyD5MLFOK2Op+xr1oej3VVkERGC6BLiHTcxsZSx1X7q3fRrhshKYMJeRvD\/4wQ8cv2vxvne8KbEjdVbwxAlc\/5vb7q9fjE9ZG+fBZSLGyljqReJhWDa2aCy1i0DMBHRvN3A6EU2pBKbGw3jkja+tcTQNNS4B3sbIh139yn\/\/3+4ffeZ\/RSfWxb+Vs85R92pJCtb6WpnkxcrWJisCXSLAPaN7u0snWm0vSmCqcVOvFhDgIccHxcXwgXVZa3jm9\/\/HPpIkHr5o9OuU8ZlIVhB+LKJs7bIi0DECyXZ0bycYev+iBKb3l0A3AfAL1Yjd8bCLVayPdZq+8pWvuCIRSwzW5NcpI2vDMo8kAl0gwPWM2Eus9zXrYn2s08Q9WSRiicGa\/DplZG1Y5umrlMD09eQ7um8eHPxo+fz588kvVfOL1dI5Bw+4wKejRz+dbWmWxghw7XINcy3rnj6393yDB1zg09jhNDRxLxIYfqRuCnHOawvFyxcvAW7icf7Z6LOf\/az71Kc+5T7\/+c9H\/TeUsv5JKs8Pl3hPTisTgXwC497befdG2+\/7vt7bnU9gSE74vQATdf82oZ7V5sep3B4CPOgeffRRV1Xvete7KvetOmfJfmOtCy7tOUWtVAQOEuAantS90ub7Hi4HaXXf0\/kEpugISV6KYmjn3xo3NzddSLT7CsXIF2YnLvFw8a9hlUVABEQgdgK9T2DsgOwnMVZPW\/6d8cqVK251dXWfSGxu3LiRhG9sbCT2+vXr+2LSfdpYZ59ra2ud21f6LPqyT\/ad3uvNmzeT61cvIiACItAGAkpgdk+Jn8SQxOxWDxj+jfHixYtuaWlpn06ePOmOHz+exM8OZhO7uLi4Lybdp4119tnFfaXPoi\/7ZN\/pvR47diy5fvUiAiIgAm0g0KYEZiI885IWf0J+y\/vUqVNufn5+nxYWFtzc3FwSOjPYwZmO6ULd9tmFveTtoS\/7hEF6r7OzOwl4cjHrRQREQAQiJ7DzFTfyRY6zPPvJCokKom7jWR2L\/DaLkRUBERABERCBdhPo5uo7n8BwbCQmJuomfJSxiLIkAiIgAiIgAiIQP4FeJDDxH4NWKAIiIALdJaCdicAkCCiBmQRVjSkCIiACIiACIjBRAkpgJopXg4uACDRPQCsQARHoIgElMF08Ve1JBERABERABDpOQAlMxw9Y22uegFYgAiIgAiJQPwElMPUz1YgiIAIiIAIiIAITJqAEZsKAmx9eKxCBbhLgs5tMoR3mtYXi5RMBEWgXASUw7TovrVYERGBIgOSEz24yUR+69\/6nntW2F6SCCIhAqwlMPIFpNR0tXgREQAREQAREIEoCSmCiPBYtSgREYBwC\/PSlTH\/+Ivfm5qaTqjEwxttbW25rezupimU1lgFutV2XycF08EUJTAcPVVsSARHYIWD\/lLRTO\/h6\/vx5d+XKFbe6ulqLSIjW1tZqGauuNdU1Tmhv7BWqd+\/edRsbGxTd9evXW7f\/0N7q4tb0OOztxRdfTM6may9KYLp2otqPCIhAQqAoeSFoZWXFXbx40S0tLdWikydPusXFxVrGqmtNlcdJMQnt7cSJE2B0R44ccUcOH07Kbdx\/aG91cWt6HPZ29OjR5Gy69qIEpmsnqv2IQA8I8E9EJCgm6rZtfH7Zr5vf7NmzZ92pU6fc\/Px8LVpYWHBzc3O1jFXXmuoaJ2tvsJwZDNzMzAzFVu49a291sWtyHPY2OzubnE3XXnauuK7tSvsRARFoO4HC9ZO0mPxgfNSxJuqSCIhAtwgogenWeWo3IiACIiACItALAkpgenHM2uTIBNRBBERABEQgagJKYKI+nnuL4zfJi3QvWiUREAEREAER6DYBJTBxnu++VZG4XLp0yZ07dy5Xy8vLjth9nVURAREQAREQgQ4SUALTgkMlKbl69ap77INPuycvPxPUe576gCOmBdvREkVABERABERgbALhBGbsYTXAJAg88NAZt5Slh89MYkqNKQIiIAIiIAJRElACE+WxaFEiIAIiIAJtJKA1T4+AEpjpsdZMIiACIiACIiACNRFQAlMTSA0jAiIgAs0TiGMF\/N6eKY4VaRVdJKAEpounqj2JgAiIQEMESFz8d03q3ZENHUQPplUC04ND1hZFYFoENI8IfP\/730\/eEfnxJ97tPvTetyVlURGBSRCYmcSgGlMEREAERKDfBB554+sc6jcF7X6SBJTATJKuxp4yAU0nAiIgAiLQFwJKYPpy0tqnCIiACIiACHSIQKcSmNOnTztT6IxCbeYzG+pX1qc4ERABERABERCB6RDoTAJDAnLt2jVnou4jpJ7VZn6s30dlERABERABERCBiROoNEFnEphKu9\/tRHKDdqsyIiACIiACIiACkRPoTQKT99MV2lBeEsNnG2xubrqQ0mccihnHZ+Nvb225rQxZzDjzqG\/4fPvCxa4hWRHoHQFtuJUEepPA2OmQpJCsWN0vmy9kz58\/765cueJWV1f3icTmxo0bSZeNjY3EXr9+fV9Mus+o9bW1tWTc27fvuFu3bgV1+\/btJKbuuW2t7JN1WL2rti\/75PzSe71582ZyDelFBERABNpAoFcJTDp54YDwYYu0srLiLl686JaWlvbp5MmT7vjx40n32cFsYhcXF\/fFpPuMWj9x4kQy7vzCvFtYWAhq7shcElP33LZW9jmpsW2OGGxf9gnr9F6PHTuWXEN6mToBTSgCIlCBQGcSGH6SQjJiom488Pllv04cdUTZ4tL27Nmz7tSpU25+fn6fSCjm5naSh5nBDs50TB111jMYDNzs7GxQg9kBIfvWVse8Nobt0+pdtX3ZJ+eX3ivXVnIR6UUEREAEWkBg5ytuCxZaZokkICY\/Hh91rIm6KeSzNlkR6DwBbVAEREAEWkigUwlMC\/lrySIgAiIgAiIgAhUIKIGpAE1daiWgwURABERABERgZAJKYEZGpg4iIAIiIAIiIAJNE1AC0\/QJ1Dw\/b43NUs1TaTgREAEREAERaIyAEpjG0E9mYj6v5ty5cy6k5eVlR3IzmZk1qgiIgAiIQJ8INL1XJTBNn0DN8z\/2wafdk5efOaD3PPUBd\/Xq1Zpn03AiIAIiIAIi0AwBJTDNcJ\/YrA88dMYthfTwmYnNqYFFQAREYPoENGPfCSiB6fsVoP2LgAiIgAiIQAsJKIFp4aFpySIgAs0T0ApEQASaJaAEpln+ml0EREAEREAERKACASUwFaCpiwg0T0ArEIFuEuCdkkXq5s61q1EJKIEZlZjiRUAEREAEJkKAxOXSpUvBj4HwPxpCHwkxEfytG1QJTOuOLI4FaxUiIAIiUDcBEhg+7iHr4yD4iAh9JETd1Ns7nhKY9p6dVi4CIiACnSSQ+XEQfESEPhKik2deZVMtTWCqbFV9REAEREAEREAEukJACUxXTlL7EAEREAEREIEiAh1qVwLTocPUVkRABESgLwT4fZks9YVB3\/epBKbvV4D2LwIiIALTI1DbTOfPn898t5LepVQb5qgHUgIT9fFocSIgAiLQHQJZPzEx\/yg7zXqnkt6lNArFdscqgWn3+Wn1IiACoxBQbGMESFKKPuOFn6qUXWDmO5X0LqWyCFsfpwSm9UeoDYiACIhA\/ARIYMp8xkv8O9EKYyGgBCaWk9A6+kBAe6xA4PTp084U6k5b2o\/PV7pd9eYIZP7kRJ\/x0tyhtHRmJTAtPTgtWwT6QIAk5Nq1a85E3d93uu63WR+s71dZBESgGwSUwHTjHMvtQlEi0DECeckJyQ3q2Ja1HREQgV0CSmB2QciIgAh0iwDJDcpLYvi9jM3NTSdVY2BXzPbWltva3rZqYre37tXhmziHL9vEZmqnz3gxO2Mwp7RzrkPsnfx\/mglMJwFqUyIgAvERIHEpsyre9XLlyhW3urpai0iI1tbWahmrrjXVNU5ob+wVznfv3nUbGxsU3Y0bNxJ79+66Wx\/6qVy\/ft1Z7O3bd9ytW7eCWl+\/Q7gbJ8bGYM6yew\/trWzf2OPY24svvphw7dqLEpiunaj2IwIikPzSbxkMKysr7uLFi25paakWnTx50i0uLtYyVl1rqmuc0N5OnDiRYD5y5Ig7cvhwUr7vvvsSe+TInDu864OJxc4vzLuFhYWg5ubmkr7z89VjbAzmLLv30N7K9p1OXPXrk70dPXo04dq1l+gSGPtxr9kQ8Ly2ULx8IiACzRKwe9ZsaDWhNn6Sgt9E3fris3LaEkc7opxut\/rZs2fdqVOnHF8w6xBfmPkCWsdYsY2RtTdYzgwGbmZmhmKSmFCYGcy4wcyOz\/aCfzAYuNnZ2aBoS2Jmq8fYGDZnGZu1tzJ9Y49hb\/CGa9e0c3V1bVfajwiIQGcIkICY\/E3ho26Wsi\/8yPepXI2AeolAjASiTGD4rglYWJQuUx9FjGEK9ctrC8XLJwIiMDoB7jN6YVG6TF0SAREQgbIEokxg7Lsms7YZ6jz4sOYrshZPH0Td70MdP6Lst6ksAiJQHwHuMUYzSxlR597DUj8oeURABETgIIGoEhgeYgeXGIeH3+TOekteeoVZcVX9Nr7eWrjzlsCqHNUvn59dZ3XbmO\/ruveq8URABKZHIKoEponvwMrOmfV2SxIbe9ugvY1wlLfvlXkLXh1vP6zy1kJ\/beyTdfi+LpZD++ziPtlTeq83b96cyJOn7D02kck1qAiIQGcJRJXAGGX7js2s7+dhmPZb+ziWMRk7a4yst1vyFrXjx48n3WYHs4kd5e17Zd6CV8fbD3lnBIurujb2WbVvmT3GEtOXfcI7vddjx45xiUxM3GMMbpYyos69h6UuiYAIiEAZAlEmMDzMWDwWUUZ+mXpd4sFZNHbW2y15i5olBzODHZz1vq1uPnmLJ3vl7YG8HS4k2pKYjLcfWnvVtdk+q\/ZvS7++7JPzSO+V64praFKyewyLbB6\/bD5ZERABESgisPMVtygqgvaqDzn6kaCYqNt28Pllv25+WREQgckR8O\/Hyc2ikUVABLpIoDCBaWLTlkhg02I9oz70iDfR34SPMtZEXRIBEaifAPcyo2LTws89iJVEQAREoAyB6BIYHmJ5sgdfmc0pRgREIA4Cefc0bbqv4zgnraJWAhpswgSiS2CK9svDDhXFqV0ERKA9BLinUXtWrJWKgAg0TSC6BMb\/Toxy04A0vwiIwPgEuJcRI5mlLE2QgIYWgY4TiC6BgTffievJHR8AABAASURBVPGQw1I34TOZT1YERKAdBLifuX+x\/orxmXy\/yiIgAiKQRyDKBIaHGQ85LLIN4ENWj9VeunTJ8SFhsa5P6xKBKRA4MAX3MvcvFlkAPmR1WREQAREoQyDKBMYeZmbLbCSmmKtXr8a0HK1FBKIgYPez2SgWpUWIgAi0lkCUCQw0\/e\/QqEsiMBIBBUdJQPd1lMeiRYlAKwlElcDYww3Ld2lYo0rZZD5ZERCB+Alw37JKrO5rSEgiIAJ1EIgqgeHhxqbS1nz4EfXIpeWJgAjsErB7Nm1pxmeiLomACIhAWQJRJTD+ovluDfk+lUVABNpNgHsatXsXWr0IiMDkCJQfOdoExr4rw+qBV\/5AFSkCMRPgfjbpvo75pLQ2EYifQLQJTOjhhg\/Fj1UrFAERCBEI3b\/4UChePhGYNgHN1x4CUSYwPMz4Lg3ro8Rn8v0qi4AIxE+A+5n7F+uvFp\/J96ssAiIgAnkEoktg\/AcZZRZvlrIkAiLQPgLcw4iVpy0+yQhM3\/Khm6ays48a74\/70g\/X\/KrKIlCZQHQJTPq7M9tZlt\/aZUVABOIlkHX\/Zvnj3Um3VkYiwieHnzt3zqHl5eXCTxH3+5w\/f74UEPp8+tOfTmK\/9MmPOPQjJTIJD71UJxBdAmNbsQebWfPLjkeAB0mexhtdvdtOYNLrt\/vZ7KTn0\/j5BHgW8MnhH3\/i3e5D732bo5zfwyUJDnHWpyie9u9\/\/\/vJ2L\/w4\/Puqbc\/6K5\/++u4JREYi8DMWL0n2JkfM\/OQw05wmt4NzXdMfKeVpeUS34H1Dpo2XBsB7mfd17XhrG2gR974OodGGZB4NEqfN983cG9fes0oXRQrApkEok1gWLE97ChL9RB47INPuycvPxPUe576QPJdUj0zVRlFffpAQPd1H045e4+HDkX9ZSd74WqJjkC0VxLfpUVHqwMLeuChM24pSw+f6cAOtYWYCei+jvl0tDYRaBeBqBIYe7hh\/e\/SqIMVa6JetzSeCIhA\/QS4ZxkVq\/saEpIIiEAdBKJKYHi4sSmsPeysbpY2RF0SARGIn4Ddr1jd1\/Gfl1YoAhUINNIlqgTGJ8DDzq+rLAIi0H4Cuq\/bf4bagQjEQiDaBAZA\/ndr1CUREIH2E9B93f4zjG4HWlAvCUSbwNhDDtvLk9GmRaCDBLif+SkMtoPb05ZEQASmSCDaBIaHHBzMUpZEQATaTcDuZ7Pt3s3e6lUQARFogEB0CUzWgy3L3wAzTSkCIjAigaz7N8s\/4vAKFwER6CGB6BIYfrSMOIsiS4wkAr0n0AIA3MuIpRZZYiQREAERKCIQXQLDgvmuzB5y1CUREIH2E9B93f4z1A5EICYCUSYwAOJhh7VEJm1pS4sYU7qNOm1YX\/h8+W0qlyKgIBEoTaDKfV16cAVGRWD9znpU69FiukcgqgSGRALEZinbAy9tafNFH2JM1NPtft0vWx+s71dZBERgfAJ2L5plRLvX0pY2qZ0E7t69myz80qVLiX3uuWfds889l5TNl1T0IgI1EYgqgfEfZv7DLnevJRtt7FA4c6FQm3wiIALjEbB7D6v7bDyWMffe2Hg5Wd5b\/84Tib3\/TW9xr37gwaRsvqSiFxGoiUBUCYy\/Jx521O2Bl7a01SXmQjZHaNwXXnjBbW5uBhWKz4qt4rfxt7e23FamtpOw7JiidsbeiamyRvUJXxtt4pJcQBN+4T5jCrvX0pY2qd0E3vDwu5INzN933CEq5qMsxUOg7SuJMoGxh5o97LBp1QWeccuMdf78eXflyhW3urq6TyQ2N27cSIbY2NhILC\/Xr1\/fF5fuN0p9bW2NId3t23fcrVu3glpfv5MbU9TOuBYTWjv7ZB2jrLuNsX3ZJ2eT3uvNmzeTa2hSL9O8rye1B40rAiIQD4HoEhgSCgQie+BhfdFWlxi3zFgrKyvu4sWLbmlpaZ9Onjzpjh8\/ngwxO5hNLC+Li4v74tL9RqmfOHGCId38wrxbWFgIam5ubidmPhxT1M64FhNaO\/sM+UfZRxti+7JPziK912PHjiXX0CReuKcRY9s9h\/VFm9QnAtqrCIxHILoEhgeavyUeer78Nr9MDH1N1K0dn5XTljjaEeV0u9XPnj3rTp065eaHCYIv\/wv\/zOAeTj+mjjLrGAwGbnZ2NijakpjZcExRO+NaTGi9ts9QW5d8fdknZ5beK9cA19AkxP3lj8u95stvU1kEREAEyhC49xW3TPSUYnjYIabD+sKXpawHIn76mKXsCz\/yfSqLgAjUS8DuY0a1sll805bmEwERaDeBKBMYkgkTeK1sFp8kAiLQLgJ2\/2JZOdYXvlFkyQ821C\/LH4qVTwREoH0EoktgeKD5GNN1v01lEWgvgX6tPH0fp+uj0iA5YQwTdX+MdN1vU1kERKAbBKJLYLqBVbsQARFokgCJTZn5eSdWm97qXvdajVHy8Qvb5T5G4V6fbbe124f+5je7PWwb\/p9Ut7Z2xqZiPvpsHfhYiJ24cBsf9YCKYnba62bV5vHg3kUpgeniqZbYk0JEQAScy\/p4BN5mXkUkRG36uAHWynXAp+jax0CEPkYBFra3e33WnfWh\/8sv73yMxJ3dPyHwyiskG68wvKM9KQxftrZ2fKGPhbCPcgi18VEPqCjG2rP2wV7Ssr2l\/V2os7cXX3xxSL57\/yuB6d6ZakciIAIlCWR9PAJvM6+i9FvTq4wxzT72EQ1HjhxxRw4fTqhlfVyC7e1en7m9PvS3d7Ed3h1nZjDjDs0MkjFpTwrDF\/PZO+F4N5zJPsoh1FY2xsbI2keIr+0t1NZ2H3s7evTokHz3\/p9pZkuaVQREQASaJ5D18Qh8Aa0ivsjyBbRK36b6cAozg4GbmZmheOCjImxd\/t4InBnM7PWZGQzcoUM7\/WdnBzS7mUOHhnLJf4NhbFIYvswcGr4M\/x8M40h6fA2G4wybXKjN4gYFMdZu6y5j\/b2ViW9TDHuDHVy7pp0rrmu70n5EQAQ6TYDfceEXdU3UbcP4rCwrAp0joA3tEVACs4dCBREQgTYRIGkx+evGR90sZUkERKB7BJTAdO9MtSMREAERmBSB1ozLL6\/mqTUb0UIzCSiByUSjBhEQAREQgbYS4B1m586dc1laXl52JDht3Z\/W7ZwSGF0FIiAC7SGglYpASQKPffBp9+TlZ4J6z1MfcFevXi05ksJiJaAEJtaT0bpEQAREQAQqE3jgoTNuKUsPn6k8rjrGQ0AJTDxnoZXET0ArFIHeEuAD7JABWL+zvvcBdXfX180tKwJTI6AEZkKo9W+rEwKrYUVABKZOgOfZ5cuX3YULF9z73\/\/+ZP7nnnvWffNb30rKzz77rPvOn38nKetFBKZFQAnMhEjzC2Sj\/JIYD4gs7S1RBREQARFogADPJn5n5Cf\/6YfdmX+8k8Dc\/6a3uNf82I8nq3ntj7\/V3Xf\/YlLWiwhMi4ASmAmRft873lT6l8R4OFy6dCnzt+VJhia0TA0rAiIgAqUJvP6tP5H8Xgkd5u877o4svIqim3vVMXd4oZsfV59sUC9REhglgYlyA7Eu6pE3vrb00khg+O7msYzfmuc35ksPpkAREAEREAER6AEBJTARHXLmb83rN+YjOiUtRQREQARGJaD4SRBQAjMJqhpTBERABERABERgogSUwEwUrwYXAREQgeYJaAUi0EUCSmC6eKrakwiIgAiIgAh0nIASmI4fsLYnAs0T0ApEQAREoH4CSmDqZ6oRRUAEREAEREAEJkxACcyEAWv45gloBSIgAiIgAt0joASme2eqHYmACIiACIhA5wkogZn4EWsCERABERABERCBugkogambqMYTAREQAREQAREYn0DBCEpgCgCpWQREQAREQAREID4CSmDiOxOtSAREQAREoHkCWkHkBHqRwJw+fdqZQudBW8gvnwiIgAiIgAiIQJwEOp\/AkJxcu3bNmaj7R5Gu+20qi4AIiEBjBDSxCIhALoHOJzC5ux82ktgMTeH\/L7zwgtvc3Awqr3NWH99v\/be3ttxWUNtJSHY7\/YpiitrvjeGvTeXwmXeRS3KR6UUEREAEWkKg9wlM2XM6f\/68u3LliltdXd0nEpsbN24kw2xsbCSWFytfv359X3y6P\/W1tTW6uNu377hbt24d0Pr6ndx2+hTFFLX7Y4TWzD5ZJ+vtsvqyT84wvdebN28m19nui4wIiIAIRE1ACUzJ41lZWXEXL150S0tL+3Ty5El3\/PjxZJTZwWxiebHy4uLivvh0f+onTpygi5tfmHcLCwsHNDc3t9M+H26nT1FMUbs\/RmjN7DPkZ\/1dUl\/2yZml93rs2LHkOtOLCIiACLSBgBKYkqd09uxZd+rUKTc\/TCJ8+V\/4Zwb3cFrZj80rs4zBYOBmZ2cPCH\/SPhtup09RTFG7P0ZonbbPUNtEfCnO05qjL\/uEZ3qvXANcZ5IIiIAItIHAva+4bVhthTXyOy78oq6Jug2Dz8qyIiACIiACIiAC7SHQ+QSGoyBpMVE34aNslvKuZERABERABERABCIm0IsEJmL+WpoIiIAIiIAIdIjA9LaiBGZ6rDWTCIiACIiACIhATQSUwNQEUsOIgAiIgAg0T2CUFfBRAoiPiECUTaOMo9hmCCiBaYa7ZhUBERABEWiYAJ\/vde7cOff444+7CxcuJJY6Wl5ediQzDS9R0+cQUAKTA0dNIiACIjAaAUVPi8BLP1xzPwpolPkf++DT7snLz7gnPvZb7u99+N+5f\/D0p5L6e576gLt69eooQym2AQJKYBqArilFQAREQASqE3jNkRn3pU9+xP3BR5cPCH\/ZkR946IxbGuqBt73Lvf6tPzEsv2uooe\/hM2WHUFyDBJTANAhfU4tA3QQ0ngj0gcDNjS332FvekGz1V\/\/uO90\/OfPmA+XEoZdOE1AC0+nj1eZEQAREoJsE3r50f7Kxtz\/wGvf2pdccKCcOvXSagBKYTh\/vtDen+URABESgWQIbd241uwDNPjUCSmCmhloTiYAIiIAIiIAI1EWgUwlMXVA0jgiIgAiIgAiIQNwElMDEfT5anQiIgAiIgAhMmkArx1cC08pj06JFQAREQAREoN8ElMD0+\/y1exEQARFonoBWIAIVCCiBqQBNXURABKZH4PTp084UmtXasNZO2Zf5ZUVABLpDQAlMd85SOxGBzhEgCbl27ZozUfc3Sd3asNStnbrJfBlWbhEQgRYSUALTwkPTkkVABIoJkMygvEj+WN\/m5qbrq4zN9taW29reTqohFknD8GVre8ttDzUsDu32UJTc0N4rb23tjLM9HG\/4fxJgPirmS+Zk3n3a7bvPt+W29tV3Y3YH8ufZV97XJ2OM3Rj6+XOwThRi0UYfe+milMB08VS1p3YR0GonQsB++pKXxJw\/f95duXLFra6u1iISorW1tVrGqmtNeeOwVuDfvXvXbWxsUHTXr18\/sH6LW19fd+t31pO4V14hKXhlr0xCQoWxsH67+fBvbe30uX37jrt169Y+ra\/fIcQkmPwIAAAQAElEQVSF2izWYkg4CPbnobw9TErwlxnDj7lz5956bt++zRBBFnk8Y2zjmnzxxReT\/XTtRQlM105U+xEBEUj+yakMhpWVFXfx4kW3tLRUi06ePOkWFxdrGauuNeWNc+LEiQTTkSNH3JHDh5NyaP0WNzc35+bm55K4mcGMOzQz8MozSZmxKPjt5sNvfebn593CwsI+zQ3HJybUZrEWMzOzM58\/z055x19mDD+G8tGjR5P1zB3Z2WOIRR7PGNu4JtkXXLumnZPu2q60n1EIKFYEOkcg76cu\/mbPnj3rTp065fjiVYf4IssX2DrGmtYY8JgZDJwlBFnzEjcYJiwzQ1GeOXTIzRxyyX8zw\/Lw\/6Q8GMwkFt\/Mbrv5aNjzzQ7c7OzsPg2G6yBmEGizWIs5dOgQocM1HBrKJf\/NDH3D\/5NymTEshjFNzIOfQbJYtMnPNcme2E\/XtHOldW1X2o8IiEAnCPDPQCQjJuq2MXzUsSbqtGPTPvySCIhAdwg0n8B0h6V2IgIiMAECJCMmf3h81LEm6qaQz9pkRUAE2k9ACcyEz5BfoELpafCZ0m159R\/9cM0hPyZd99uqlG1dvuWX+FCV8dRHBERABESgfgJ9H1EJzISvAN7lcO7cOfeL73vCkRAwHfaj\/+KfO\/zoYx\/7GO5CvTRMXr7ymX\/v\/uCjy+5Ln\/xIksiQvOCjXjhAyQBbM2szPf744+7ChQvul37pl\/b2UXI4hYmACIiACIhA7QSUwNSOdP+A73vHmxLH1771fGJ5IYGxOu3U8ReJBOb6t7\/uHnvLGxyWeN9HvQ499sGn3ZOXn9mnJz72W+4dP7Psrl69WscUGkMERKD1BLq\/AZ7Neeo+gbh3qARmwufzyBtfmztDUXuo89uX7j\/gDvkOBJV0PPDQGbeU0gNve5d7\/VvfWXIEhYmACIhA+wmEfhptP5XGLi8v6yfSDR6zEpgG4WtqERCB6gTUUwQmTSD002j76fR7nvqAfiI96QMoGF8JTAEgNYuACIiACPSTQOin0Xs\/nX74TD+hRLTrTiUw9rkP2BBj\/CZrt7pZ88uKQD4BtYqACIiACDRJoDMJDAmIfe4DlroPljp+E3VrNx\/WfLIiIAIiIAIiIALxEuhMAjMOYpIZNM4Y0+6r+URABERABESgzwSUwAxPn5+8oLwkhrfSbW5uupCGQxz4f3t7O\/GZpWJ9KYfEX1HlL6we1M5YW1s71sbciQ\/5+Cuxae3GbaX9fj07hjm3d+e3fciGr4e2cgldk\/J1gwDPr5Bsd3fXd\/7CtNVlRaANBComMG3YWrk1kriUieTtdFeuXHGrq6v7xEPhxo0byRAbGxuJ5eXll1\/GOLNUrl+\/nvT1P9HW73P79h1369atA1pfv0N3d\/fu3cRuDZMQCsRbm+\/LG4M+oXZ8NlZWzN2NnfltH2kWXahznpxPF\/ZStIf0Xm\/evMllJXWMAOd86dKlvQ\/O5O2\/Jp5rbPfZZ591z3\/nOxQlEWgNgd4nMHk\/dfFPcWVlxV28eNEtLS3t08mTJ93x48eT0NnBbGJ5OTy7UzaLb3FxMel74sQJqon8PvML846\/HJoWf92W4CNHjmD2\/dVYa5uZ2TlK\/kpquj91i8tqLxNj89s+0iy6UOc8u7w\/\/4zSez127FhyfemlWwRIYPgAytBbgnkrMLs9trjkXnrpJYrJ55rQx1fSoJd6CGiU2gjsfNWrbbjmBuInKSQjJuq2GnzUsSbqtGPTPvxpnT171p06dcqRAPjyv\/DPDO7hPLSbUJhlPL8fdeT3GQwGbnaY+KSFn9jB7viHDh2i6gazAzcY9qFy6NA9X7o\/dYujD\/WQ8mJom9ndk7+PrpXtPLu2r9B+0nvlmuBakrpJIPiW4N23Ah85et\/epvmpjP2Exiy+vQAVRCASAjORrKOWZZCMmPwB8VHHmqibQj5rkxUBERCBDhEo3EreT2oKOytABKZIoFMJzBS5aSoREAER6CSBvJ\/UdHLD2lRrCSiBae3RNbdw\/9\/GQ+XmVqaZoyegBYqACIhATQSUwNQEsk\/D8O\/h9m\/jIas\/cNanq0F7FQEREIFmCCiBaYZ7q2cN\/Rv5k5efcYh3NfCOh0g3qGWJgAiIgAh0hIASmI4c5DS3Efw38ofOuOSPnO2+q2Ga69FcIiACIiAC\/SOgBGaaZ665REAEREAEREAEaiGgBKYWjBpEBERABERABERgUgRC4yqBCVGRTwREQAREQAREIGoCSmCiPh4tTgREQAREoHkCWkGMBJTAxHgqWpMIiIAIiIAIiEAuASUwuXjUKAIiIALNE9AKREAEDhJQAnOQycQ89qm1E5tAA4uACIiACIhATwgogZnwQb+88fLeDPYJtlhz\/tmf\/ZkVZUUgUgJalgiIgAjER0AJzITP5OWX7yUw9gm2fFqtTfuq+xetKCsCIiACIiACIlCSgBKYkqDqCNv7BFvv02rn73t1HUN3egxtTgREQAREQATSBJTApImoLgIiIAIiIAIiED0BJTCFR6QAERABERABERCB2AgogYntRLQeERABERCB1hCwd5eGbGs2MamFTnhcJTATBtzX4UM3s\/n6ykT7FgER6B4B3lV67tw5F9Ly8rLjude9XcexIyUwcZxD51ahm7pzR6oNiUDbCExlvfbu0icvP+N88W7Tq1evTmUNfZ1ECUxfT37C+9ZNPWHAGl4ERCAKAnvvLn3ojFvy5b3bNIqFdnARSmA6eKgxbEk3dQynoDU0SkCTi4AITJSAEpiJ4tXgIiACIiACIiACkyCgBGYSVDXmxAnwi3FFmvgi4p5Aq+sRgbx7oUcYotxq3tnQFuWiW7IoJTATOij\/byBNaIreDstNf+nSpeBv\/fvvBNA7AHp7ifRq40X3A79Q3ysgkW0W\/v5zKV3Wc6r6gSmBqc4u6bm2tuY+97nPJWX\/DzP++V\/8eeL7y7\/6y8T27mWCG+aBzW\/3Z\/2iMO8E0DsAJngAGnqqBLjei5R3P3AvTHXBmmwfgXGfU0VnT\/u+CXtUUQIz5mGTwHzjG99IRvH\/MOPx178h8R199f2J1ct+Atx0edofHa5l\/qIw7wTQOwDC0ORtFQHukaKfNvIdPpvKvB90L4CnMWWeS4nnVJnz5yc6ff0pTlcTmEYu1vn7Xr037+H5o0l5dm4+sXrZT4CHLjdelrghv\/rVryYfAsVN7Gv\/SKqJwGQI+NdcVrmOmbPGNn\/eT1fsp411rENjxEeAa6DM+RMT3+onvyIlMJNnrBkCBMr8WDUrycEfGFIuEaiNAF84in7yQfJNok1s1YnpmzePXesP8N16lvQTlqr4W9NvuuffGixOCczwrE6fPu1Mw6r+nwKBMjdkVpIzyr\/p8wUiS3VsM2ts31\/HPBpjdAJ2T2NH7c358V1t1jVoP\/kghlgT\/6SMrF40L3GMkTXPKNd60VxqF4GuEeh9AsPD7dq1a85EvWuHXMd+7ty5415YfaGOoUqPkZnkjPAdJ9\/B8p1ySD\/zs7+Q\/BOVvyC++PBL2VjfHyrzxSfvu2ebc9zv0kNzp32spUjpPuyx7F7TfWOvcx\/bPY2lXmXNmdcgPw3ZvQ79a+zxxx93Fy5ccFjOv+zZZ86zO0eVtU+iz3e\/e83dvbs+iaH3xmyiwPPt+eefd7dv325i+onO2eX7vPcJTNkrJ+uLg9\/\/lVde2ataeWtra893Y\/W77gd\/ec1xs5jT4qhbOzG+LH59\/S5hzvoQb23mu33rtnvppZcOyOKy2umTF8ONvfrCajJ\/1TGK5qAd2Tpu3brlQkoWMXyhjfiQhs3J\/48s\/yv307925YD4zvbbX\/\/TJIHxz5ab\/fOf\/\/wBvx\/jl\/nuOWsO5mUeYvw+kyiXTaT83ytK7zUB1rOXrLMwDFxjWbIY\/\/z\/9j+77OZ\/8n0OW+bsbYyiOSZ1z9m99srWvWcXzxX\/+UPZ4v7iW\/\/Hrd\/ZSWA2N1\/ZexZR3npl51lnzyl89lwyH\/s1X948oTbWgWwtNo4\/D2VbxyjMeL6RwHAOPE9sjlHGoJ+vMmPAAxVdh2XWkTWG3efM0zUpgSk40QcffNCdPXvW+d9l8Z2VCf\/g\/iX3+re80y0OXnF\/\/82Liay8dPRIUn\/za17lvvzbv+6++G9\/ObHUiSWOMsuwdmJ84af96u\/9tnvt\/fcn89AHPzLf33rzW9yX\/\/iq++IXv3hAX33u\/7rDb3kks50+eTFf\/vKX3czCsbHGKJqDdmTr+KM\/\/hP3h3\/4hweEn71giQ+JNmK+fXPDfe35vzog\/Jwb52dniaUOayz1PBFDLGOF5sBHW2ievHGrtJEk8YUzS3M\/8dPuT7\/zV\/uuY1s\/ljk\/\/elPs51eKPu+Ppd8vhBMODeuo9A1iI+29DX2rb\/+f25w\/xsctszZF81jc3w5477m2rf7JSsmr502nl2zL2+415444XiW8Ezxnz+U8XFhrP\/J\/3R\/\/LufSOK2bv2Nc3duJc83yofdtoOZPafw0c6Y5rv\/xGvcYHPD2fOLsX3ZPFjf75dpoz\/PTp6hNo+VWQd7yuIRYsbzjf1hQ+340oId5581T1E74\/3R8BkHM64D7sG08B8aPne\/XHD+RWPwNYxrnj12SUpgCk6TQ19ZWXFf+MIXMvV7v\/Mf3W9\/4tfdO371N9zF3\/x0Iiub\/c3\/\/Jl9\/akTSzvlvPH9tv\/0O7+TzOP3Md9v\/OYn3Gfe\/9NB\/Zdf+Yfuc5\/4aLDN+hTFFLUzTlFMUfs0x+DcfLZVy6w5S+y3rnmK1vfZf33eZem\/Xf6QK1rHz\/3czxXcDd1pLntfZ50rfs42756ivYg5Z0oM44XEGHlz0KcoJq+dNp5dS7\/8cffOj\/yW41nCmopE3NLFf5M8i3iOWZm90Ndvp2y+H\/uX\/yHp4z+\/aBtV9OfZ6c\/tl9kTbLLEvvO4FrUzblFMUbuNYcyyGPz+f\/3dwud20Rh8DevO3XtvJ0pg7rHILPGwe\/TRR50kBpO+Bpocn+s88yboYAP7bZK35tbzZFrXANd6B29hvQvJfsGPX\/JD1Lt40NqTCPSJAPcx97OJep\/2r72KQB8I6Ccww1Pm4WYaVnv8v7YuAt0hYPc0tju70k5EQASMgBIYI1HR2nd42IpDRNONPfjyFzaq3+8bS5k9hNaC3+S3mw9bxu\/HNFlOr5e14POFzzSq3\/rJZhPwmVLOjmxPC\/swtWfV+Su1\/ZjNj25HK3sJrRS\/KdTeRl9UCUzbAHIx8N2diXrb9pBer+0Fa23si7qJOm1Y82Gp449RWWvDz9pN1Fk\/1nxY6nl+2mKQrTO0FvZhsnbizYelThuWuok6fqk8AWOHLd8rzkjOn32YqMe50tFXZXvCjt47rh5Z54Kf\/Zmox7XyaqtRAlONW2d7cWGjrm2QG7drewrtJ2+fnCsK9ZOvfgKwRvWPrBHrJMAZoTrHbGCsZMq8+z8J6NiLEpiOHei42+EGQF25ocfl0aX+nCvS2dZ3qrBMy0aHNaLdfLLxEeCMkM4pvrMpWpESsjSD\/gAABSRJREFUmCJCPWrnJu7Rdnu1VZ3tZI4brmkxEz5sb9TSjeqcWnpwu8tWArMLQsYlf9BSHLpJQN9dTvdcxXu6vKvOpnOqSi6OfkpgxjgHsnduABP1MYZrvCvrD+3F99NOncViqZuo42+TWLOtH0ud9WOpm6jn+WmLWaw\/vRfW6\/tpp57npy1CRbckOMITUY5ugSMuiD2wFxP1EYeIMpx9dG1PIdD+Ptkv9VBc23xKYMY8MS4E05hDRdE9ay\/mx\/oLpW7y\/TGWWWdoXfhNfrv5sGX8fkyT5fR6bS34kdXN4jOZD2s+LHVpNAJwQ6P1ijeavZjiXeXoK+vanthPiAJ+U6i9jT4lMG08Na05LgJajQiIgAiIwNQJKIGZOnJNKAIiIAIiIAIiMC4BJTDjEmy+\/1RXwL+fhibM8vuxFmPW2orqFpe2oX74TOn4rDrxWW3yi0CbCNR1LTOOrzwGxKXbQz6LCbWV9YXG8Pv6ZYvFhvwhX1Ysfik+Akpg4juT6FeUvvHT9bo2UGVc+zdebJX+da1d44hA2wlwD5nK3kvEIfaORX7Zr\/v+dJk6It5EHVE3m1Wm3UQM+6BO2RSq45PaQ2D8BKY9e9VKO0SAh5A9lLK2RTtxWe3mLxtn8bIiIAI7BLi\/uH92as5RTos232d1s7Sly4xrPt9SRvQxher4QrI+IWvxtNn85pONk4ASmDjPJepV+Tc4Nzp1f8H4TL7fysTTTh1bVCeuDjGXqY7xNIYItIWAXfdYf83Ufflt45YZt2iMdIzVeSbk9SXORJyVsdRNRXXi0jH4piXNMx4BJTDj8VPvFAEeBjx8TNRTIaWq9CfQLOVxxVimqusadw3qLwLTJsC1btc9ljprwFJH1M1SRrSb0m20Z4k+6baQjxjGpQ1rdWyRiDcRa2UsdVOoznzWLttuAkpg2n1+Wv0IBHhwmUboplAR6CiBnU\/f5p4IbZAv\/qZQe5aPPoyJtRjK+Kxu1nxYX9aeZdOx6XpWP\/m7RUAJTLfOc2q7sQcSdmqTjjERDzjWahpjKHUVgc4QsPsBO+lNheYwHxaxBt\/afYvfRLsv\/H6dMj6p+wSUwHT\/jKPcIQ8Z\/+GUrhct2uLz4vzx64jLG0NtoxNQj+YJcI+YqqwmdB8yXshfZfx0H8ZOi5i0jzr+IhHHWv24kM9vVzkeAkpg4jmL1q0kfeOzAXw8AEzU8VcRfRlnlL7Em+hvfSmbH2t+WRHoGgGubxN7S1\/71PEjyib64BtHjMF4jGGWcp6Iox+ibLFWx5qP9rRoS\/uo4w8pry0UL1+8BJTAxHs2Ua4s6+b3\/ZRN\/ibwjVInNt0Hn4m2vIebxZkl\/p6uJW7640sqehGBlhPgWvZl28nycf2biPHjrVxk6ccYxFHGZsnirJ06oh+iTBuWOmUsdcrjiDHSYjzzWZn5KEvxE1ACE\/8ZaYU5BMZ92IzbP2dpahKB6Alw\/ZvGWSxjlOlPHLJYysivU\/Z9oTo+UzrW\/GatHZsn4mnHSu0goASmoXPStCIgAiIgAiIgAtUJKIGpzk49RUAEREAEREAEpktgbzYlMHsoVBABERABERABEWgLASUwbTkprVMEREAERKB5AlpBNASUwERzFFqICIiACIiACIhAWQJKYMqSUpwIiIAINE9AKxABEdgloARmF4SMCIiACIiACIhAewgogWnPWWmlItA8Aa1ABERABCIhoAQmkoPQMkRABERABERABMoTUAJTnpUimyegFYiACIiACIhAQuD\/AwAA\/\/9n5pAZAAAABklEQVQDAMWYXN3qnSAjAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:4764bc2d]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  --- R05 | Section 10: Save Checkpoint and Summary  [Research L4] ---\n","truncated":false}}
%---
%[output:82a7fcd8]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  チェックポイント保存完了 -> result\/r05_checkpoint.mat\n","truncated":false}}
%---
%[output:791b211d]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]    R06で読み込む: load(\"result\/r05_checkpoint.mat\")\n","truncated":false}}
%---
%[output:016a993f]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  === R05 まとめ ===\n","truncated":false}}
%---
%[output:30bf22a8]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  コーパス:         500分子 有効FDA薬SMILES (拡張後 500分子で訓練)\n","truncated":false}}
%---
%[output:7ee6f01a]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  語彙:     37文字  |  最大系列長: 100\n","truncated":false}}
%---
%[output:62de69f6]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  損失プラトー:   val=2.6101 (エポック70+)  --  ランダムベースライン=3.6109  (パープレキシティ=13.6)\n","truncated":false}}
%---
%[output:1ef8bd0c]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  --- 生成指標 (N=300ずつ; 二項型SE~1.7%)\n","truncated":false}}
%---
%[output:258009b5]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  マルコフモデル:   有効性=9.7%  多様性=93.1%  新規性=93.1%\n","truncated":false}}
%---
%[output:88db08b4]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  LSTMモデル:     有効性=5.3%  多様性=68.8%  新規性=100.0%\n","truncated":false}}
%---
%[output:0ced4830]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  警告: N=300では有効率ギャップは統計的に有意ではない (p~0.10)\n","truncated":false}}
%---
%[output:0afaaf2d]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]    --> 損失プラトーが信頼できる証拠。有効率数値は参考値にすぎない。\n","truncated":false}}
%---
%[output:0fbf1450]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  アーキテクチャ:   LSTM(128) -> Dropout(0.30) -> FC(37) -> Softmax\n","truncated":false}}
%---
%[output:93bc424e]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  パラメータ数:     79621  (18000訓練トークンに対し過パラメータ化)\n","truncated":false}}
%---
%[output:835ea5f8]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  ---\n","truncated":false}}
%---
%[output:2beeb9ee]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]  重要な教訓:\n","truncated":false}}
%---
%[output:34d2e8df]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]    1. 主要証拠: val損失が早期にプラトー -- LSTMは数百分子ではSMILES文法を学習できない\n","truncated":false}}
%---
%[output:02aa3d3d]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]       (エポック数ではなくデータスケールのボトルネック。コードのバグではない)\n","truncated":false}}
%---
%[output:099321a0]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]    2. 有効率ギャップ（Markov vs LSTM）は参考値だが、N=300で統計的に有意ではない\n","truncated":false}}
%---
%[output:74850158]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]       有効率数値でなく損失カーブで判断すること\n","truncated":false}}
%---
%[output:4753480e]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]    3. 帰納バイアス（Markov: 局所遷移）は小さなNで表現力を上回る\n","truncated":false}}
%---
%[output:642bae52]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]    4. 本番モデル（REINVENT, MolGPT）は10^6-10^7分子を使用する\n","truncated":false}}
%---
%[output:64d3368c]
%   data: {"dataType":"text","outputData":{"text":"[12:38:41][INFO]    5. 次のステップ -> R06: REINFORCE微調整で報酬駆動改善を探索する\n","truncated":false}}
%---
