%[text] # S05: 未知物質の同定 -- 法科学化学の課題
%[text] EasyMolKit 応用ストーリー -- レイヤー 2
%[text] ストーリー: 午前 2 時。刑事が緊急の依頼で法科学ラボに電話をかけてきた。疑わしい中毒事件の現場で、ラベルのないカプセルが発見された。被害者は安定した状態だが、摂取した物質を特定できない。
%[text] ラボは LC-MS/MS（液体クロマトグラフィー・タンデム質量分析）を実行し、分子構造を SMILES 文字列として再構築した。あなたのタスク: 未知化合物のフィンガープリントを 55 化合物の法科学参照データベースと比較し、カプセルに何が入っていたかを特定する。
%[text] **この教材では次のことを行う:**
%[text] 1. 未知化合物のフィンガープリントを計算する（正体は封印）。
%[text] 2. 55 化合物の法科学参照データベースを読み込む。
%[text] 3. 全参照化合物のモルガンフィンガープリントを計算する。
%[text] 4. 一括同定検索を実行し、全候補をランク付けする。
%[text] 5. 物性プロファイル付きの容疑者ショートリストを作成する。
%[text] 6. 化合物の正体を明かし、法科学的所見を解釈する。
%[text] 7. MACCS キーで結果をクロスバリデーションする。 \
%[text] 学習目標
%[text] - フィンガープリント類似度を化合物スクリーニングではなく「同定」に応用する
%[text] - T=1.0（確定一致）と T\<1.0（構造アナログ）を区別する
%[text] - FP 類似度＋分子特性を組み合わせて法科学的結論を導く
%[text] - データベースカバレッジを理解する: 全ヒットで T\<1.0 の意味
%[text] - 2 種の独立したフィンガープリント型でクロスバリデーションする \
%[text] 前提条件
%[text] - F03（フィンガープリント）と F04（類似度）の完了
%[text] - 推奨: F04 の類似検索
%[text] - 追加ツールボックス不要（MATLAB 単独で実行できる） \
%[text] **推定所要時間:** 25〜40 分
%[text] データ:
%[text] - `data/list/forensic_challenge.csv` -- 55 化合物の法科学参照 DB
%[text] - 列: ID, Name, SMILES, is\_drug, ChEMBLID, Category, Source
%[text] - 化合物: 日用化学品・食品添加物・処方薬（ChEMBL CC-BY-SA 3.0 / PubChem CC0） \
%[text] 参照文献Rogers D & Hahn M (2010) Extended-connectivity fingerprints. J Chem Inf Model 50:742-754. doi:10.1021/ci100050t
%[text] Daylight Chemical Information Systems (1992) SMARTS -- A Language for Describing Molecular Patterns. (MACCS keys definition)
%[text] Stein SE & Scott DR (1994) Optimization and testing of mass spectral library search algorithms for compound identification. J Am Soc Mass Spectrom 5:859-866. doi:10.1016/1044-0305(94)87009-8
%[text] Swamidass SJ & Baldi P (2007) Bounds and algorithms for fast exact searches of chemical fingerprints in linear and sublinear time. J Chem Inf Model 47:302-317. doi:10.1021/ci600358f
%[text] **実行方法:** Ctrl+Enter でセクションを 1 つずつ実行
%%
%[text] ## セクション 0: セットアップ
%[text] どのフォルダーから実行しても動くように、EasyMolKit のルートフォルダーを探して移動する。
emkStarts = string({pwd, fileparts(which("logInfo"))});
if matlab.desktop.editor.isEditorAvailable, emkStarts(end+1) = fileparts(matlab.desktop.editor.getActiveFilename); end
for d = emkStarts
    while ~isfolder(fullfile(d, "src", "+emk")) && d ~= fileparts(d), d = fileparts(d); end
    if isfolder(fullfile(d, "src", "+emk")), cd(d); break; end
end
addpath(genpath("src"));
logSection("S05", "セクション 0: セットアップ", "Stories L2"); %[output:978e0264]
emk.setup.initPython(); %[output:911d4879]
%[text] メイン実行前に Python/RDKit プロセスをウォームアップする
mol_warmup = emk.mol.fromSmiles("C");   % メタン -- 軽量
clear mol_warmup;
logInfo("S05: セットアップ完了"); %[output:426f959a]
%%
%[text] ## セクション 1: 未知化合物
logSection("S05", "セクション 1: 未知化合物", "Stories L2"); %[output:7540b32a]
%[text] **概念:** 法科学化合物同定ワークフロー。現代の法科学化学では LC-MS/MS を用いて未知物質の分子構造を決定する。ワークフローは次のように進む:
%[text] 1. \[未知サンプル\]
%[text] 2. \[LC-MS/MS\] --\> SMILES 文字列（分子構造）
%[text] 3. \[フィンガープリントの計算\]
%[text] 4. \[参照 DB と比較\] --\> ランク付き候補リスト \
%[text] T の読み方:
%[text] - T = 1.0 --\> フィンガープリント確定一致
%[text] - T \>= 0.85 --\> 非常に近い構造アナログ
%[text] - T \>= 0.65 --\> 同一環系・スキャフォールドファミリー
%[text] - T \< 0.65 --\> データベース内に近い一致なし \
%[text] （この線はセクション 4 と同じ。教材内の目安で、docs/cookbook.md の表にまとめてある）
%[text] 中間の線に 0.65 を使うのは、同定が目的だからである。同定では本命が T = 1.0 の確定一致で、0.65 は「DB に近い一致が無い」と言い切るための下限にあたる。低い線で「一致あり」と報告する方が法科学では危険なので、この向きに置いている。同じ中間の線を、クラスタリングの A02 は 0.70、バーチャルスクリーニングの R01 は0.60 に置いている（R01 は見逃しを避けたいため）。用途で変わる値である。
%[text] **重要な注意点:** T = 1.0 はモルガンフィンガープリントが一致していることを証明する。これは非常に強力な証拠だが、それ単独では法的に確認された同定と同等ではない。完全な法科学レポートには保持時間・精密質量・MS/MS フラグメンテーションパターンの一致も必要である。この教材ではフィンガープリントのステップに焦点を当てる。
%[text] **封印された証拠品**（法科学ラボ内部使用のみ）
%[text] - **証拠タグ:** FC-2026-0004
%[text] - **サンプル種別:** カプセルからの白色粉末（0.3 g）
%[text] - **現場:** アパートのキッチン、コップの水
%[text] - **証拠保管連鎖:** ラボ受取 02:14 時
%[text] - SMILES は 07:55 時に LC-MS/MS から再構築
%[text] - **学習者へのメモ:** 下記の UNKNOWN\_SMILES 変数に質量スペクトロメータからの構造が格納されている。真の課題体験のため、分析を完了する前に SMILES を調べないようにすること。正体はセクション 6 で明かす。 \
UNKNOWN_SMILES = "CN(C)CCCN1c2ccccc2CCc2ccccc21";   % sealed
mol_unk = emk.mol.fromSmiles(UNKNOWN_SMILES);
%[text] フィンガープリントを計算する -- 正体はまだ不明
fp_unk = emk.fingerprint.morgan(mol_unk);
%[text] 容疑者レポート用の基本物性プロファイル
PROP_NAMES = ["MolWt", "LogP", "TPSA", "NumHDonors", "NumHAcceptors", ...
              "NumRotatableBonds", "RingCount"];
desc_unk = emk.descriptor.calculate(mol_unk, PROP_NAMES);
logInfo("未知化合物 -- 証拠品 FC-2026-0004"); %[output:629a67ba]
logInfo("  分子量          : %.1f Da", desc_unk.MolWt); %[output:25d98242]
logInfo("  LogP            : %.2f      （親油性 -- オクタノール/水）", desc_unk.LogP); %[output:50c5642f]
logInfo("  TPSA            : %.1f A^2  （極性表面積）", desc_unk.TPSA); %[output:97e3a914]
logInfo("  HBD             : %d        （水素結合供与体数）", desc_unk.NumHDonors); %[output:3cb3001e]
logInfo("  HBA             : %d        （水素結合受容体数）", desc_unk.NumHAcceptors); %[output:49282ba0]
logInfo("  回転可能結合数  : %d", desc_unk.NumRotatableBonds); %[output:651696d1]
logInfo("  環数            : %d", desc_unk.RingCount); %[output:9252ffa3]
nOnBits_unk = sum(emk.fingerprint.toArray(fp_unk));
logInfo("  ECFP4 ON ビット数: %d / 2048 (密度 %.1f%%)", ... %[output:group:60616c6a] %[output:09117121]
    nOnBits_unk, 100 * nOnBits_unk / 2048); %[output:group:60616c6a] %[output:09117121]
%[text] 構造を描く -- 形状は見えるが名前は封印されている
figure("Name", "未知化合物 -- FC-2026-0004", "Position", [100 100 440 380]); %[output:78518721]
emk.viz.draw2d(mol_unk, Title="未知化合物  [FC-2026-0004]"); %[output:78518721]
%[text] **仮説を立てる:** データベース検索の前に、物性だけで正体を絞り込む。
%[text] - リピンスキーの Ro5（MW \<= 500,LogP \<= 5, HBD \<= 5, HBA \<= 10）は 4 つとも PASS。薬物様の分子である。
%[text] - TPSA が非常に低い（\< 20 A^2）。TPSA \< 90 は腸管吸収、TPSA \< 60 は脳への透過を示唆する。中枢神経系の薬は血液脳関門を通るために、意図的に低 TPSA に設計されている。
%[text] - 環数が 3 で HBD が 0。NH や OH を持たない 3 環の構造は、三環系抗うつ薬、三環系抗精神病薬、一部の抗ヒスタミン薬に共通する特徴である。構造図からも、ベンゼン環、中央環の大きさ、窒素の置換基を見て化合物クラスを推測できる。この仮説をセクション 4 の検索結果と突き合わせる。 \
%%
%[text] ## セクション 2: 法科学参照データベースを読み込む
logSection("S05", "セクション 2: 法科学参照データベースを読み込む", "Stories L2"); %[output:33b82e4c]
%[text] **概念:** 参照データベース。法科学参照データベース（参照ライブラリ）は、確認済みの構造と分析データを持つ既知化合物を含む。実際の例:
%[text] - NIST/EPA/NIH 質量スペクトルライブラリ -- ~35 万エントリ
%[text] - Cayman Chemical -- ~1 万件の合成薬物・新規向精神薬
%[text] - DEA オレンジブック -- スケジュール I-V の規制物質
%[text] - SWGDRUG 参照資料 -- 押収薬物標準品 \
%[text] 今回の forensic\_challenge.csv は 3 つの化合物クラスを持つ厳選ミニデータベース:
%[text] - **処方薬:** is\_drug = 1（ChEMBL, CC-BY-SA 3.0）
%[text] - **日用化学品:** is\_drug = 0（溶剤・食品・香料・ビタミン類）
%[text] - **刺激物:** カフェイン・ニコチン・テオブロミン（PubChem CC0） \
%[text] **データベースカバレッジは重要な概念:**
%[text] - 未知物質が DB に存在する --\> T = 1.0 が達成可能
%[text] - 未知物質が DB に存在しない --\> 最高一致 T \< 1.0（アナログ）
%[text] - 未知物質が完全に新規 --\> 全 T \<\< 0.4（近い一致なし） \
DB_FILE = "data/list/forensic_challenge.csv";
refDB   = readtable(DB_FILE, "TextType", "string");
%[text] is\_drug は数値 0/1 で格納; 安全のため明示的に変換
if isnumeric(refDB.is_drug)
    refDB.is_drug = double(refDB.is_drug);
else
    refDB.is_drug = double(str2double(refDB.is_drug));
end
logInfo("法科学参照データベース: %s", DB_FILE); %[output:7fef377b]
logInfo("  総エントリ数  : %d", height(refDB)); %[output:70ed88bf]
logInfo("  処方薬        : %d", sum(refDB.is_drug == 1)); %[output:07a24917]
logInfo("  日用化学品    : %d", sum(refDB.is_drug == 0)); %[output:13d9a5e1]
%[text] ユニークなカテゴリ
cats = unique(refDB.Category);
cats = cats(~ismissing(cats));       % ステップ 1: 欠損値を除去
cats = cats(cats ~= "");             % ステップ 2: 空文字列を除去
logInfo("  カテゴリ数 (%d): %s", numel(cats), strjoin(cats, " | ")); %[output:85e0ca21]
%%
%[text] ## セクション 3: 参照データベースのモルガンフィンガープリントを計算する
logSection("S05", "セクション 3: 参照データベースのモルガンフィンガープリントを計算する", "Stories L2"); %[output:56444eaf]
%[text] **概念:** 参照フィンガープリントライブラリの構築。類似度検索を行うために、全参照化合物のフィンガープリントを事前計算する。これは検索可能なフィンガープリントインデックスを構築することに相当する。
%[text] 大規模バーチャルスクリーニング（数百万化合物）では、フィンガープリントライブラリはバイナリ形式で事前構築・保存される。ここでは 55 化合物のため、即時計算が数秒で完了する。
%[text] SMILES 文字列が無効な場合、フィンガープリント計算が失敗することがある。有効性を追跡し、有効/無効の件数を品質管理として記録する。
logInfo("参照エントリ %d 件の ECFP4 フィンガープリントを計算中...", height(refDB)); %[output:09e397d8]
ref_fps   = cell(1, height(refDB));
ref_valid = true(1, height(refDB));
for i = 1:height(refDB) %[output:group:857ef37d]
    smi = refDB.SMILES(i);
    if ~emk.mol.isValid(smi)
        logWarn("  行 %d をスキップ (%s): 無効な SMILES", i, refDB.Name(i));
        ref_valid(i) = false;
        continue;
    end
    mol_i      = emk.mol.fromSmiles(smi);
    ref_fps{i} = emk.fingerprint.morgan(mol_i);
    logProgress(i, height(refDB), "FP"); %[output:6007f81e]
end %[output:group:857ef37d]
nRefValid = sum(ref_valid);
logInfo("フィンガープリント準備完了: %d / %d エントリ", nRefValid, height(refDB)); %[output:7c52c9f5]
%[text] 有効なエントリのみのサブセットを抽出して検索に使用
ref_fps_valid   = ref_fps(ref_valid);
ref_names_valid = fillmissing(refDB.Name(ref_valid),     "constant", "");
ref_drug_valid  = refDB.is_drug(ref_valid);     % double 0/1
ref_cat_valid   = fillmissing(refDB.Category(ref_valid), "constant", "");
ref_smi_valid   = refDB.SMILES(ref_valid);
%%
%[text] ## セクション 4: 同定検索を実行する
logSection("S05", "セクション 4: 同定検索を実行する", "Stories L2"); %[output:13f6ebd2]
%[text] **概念:** 同定 vs スクリーニング。バーチャルスクリーニング（F04）の問い: "クエリに類似した化合物を探せ"法科学同定の問い:                    "未知物質は DB に存在するか？"
%[text] 同じ Tanimoto 検索が両方に答える -- 解釈が異なるだけ:
%[text] **スクリーニング解釈:** T \> 0.4 = 有用なヒット（ファルマコフォア一致）
%[text] **同定解釈**（この教材での目安。docs/cookbook.md の表）:
%[text] - T = 1.0 --\> フィンガープリント確定一致（DB がクリーンなら同一化合物）
%[text] - T \>= 0.85 --\> 非常に近い構造アナログ
%[text] - T \>= 0.65 --\> 同一環系・スキャフォールドファミリー
%[text] - T \< 0.65 --\> 近い一致なし。未知物質が DB カバレッジ外の可能性 \
%[text] `emk.similarity.rankBy` は全 N 化合物に対して 1 つのバッチ RDKit 呼び出しを実行: N 回の個別呼び出しではなく、1 回の IPC ラウンドトリップ。
tic;
id_result = emk.similarity.rankBy(fp_unk, ref_fps_valid);
tElapsed  = toc;
logInfo("同定検索完了: %d 候補を %.3f 秒でランク付け", ... %[output:group:2b56b07b] %[output:999d46c6]
    numel(id_result.Scores), tElapsed); %[output:group:2b56b07b] %[output:999d46c6]
%[text] 上位 10 件を表示
TOP_N = 10;
logInfo("--- 上位 %d 件の同定候補 ---", TOP_N); %[output:4d77fc0c]
logInfo("%-5s  %-28s  %-14s  %9s  %s", ... %[output:group:7119fc74] %[output:5a6cc48e]
    "順位", "名前", "カテゴリ", "Tanimoto", "評価"); %[output:group:7119fc74] %[output:5a6cc48e]
for k = 1:min(TOP_N, numel(id_result.Scores)) %[output:group:7330cd4b]
    idx   = id_result.Indices(k);
    score = id_result.Scores(k);
    name  = ref_names_valid(idx);
    cat   = ref_cat_valid(idx);
    if score >= 1.0 - 1e-6
        flag = "*** 確定一致 ***";
    elseif score >= 0.85
        flag = "非常に近いアナログ";
    elseif score >= 0.65
        flag = "同一スキャフォールドファミリー";
    elseif score >= 0.40
        flag = "中程度の類似性";
    else
        flag = "低類似性";
    end
    logInfo("  %2d.  %-28s  %-14s  %9.4f  %s", k, name, cat, score, flag); %[output:6c9be720]
end %[output:group:7330cd4b]
%[text] **読み方:** 1 位のスコアが T = 1.0 なら完全一致、T \< 1.0 なら構造アナログである。
%[text] 1 位と 2 位のスコア差が大きい（目安 0.2 超）と、唯一の同定を強く支持する。
%[text] スコア全体の分布を見ると、ほとんどの参照化合物は T \< 0.2 で、未知物質は構造的に特異的だと
%[text] わかる。2 位以降は、未知物質と構造が関連した化合物になる。
%%
%[text] ## セクション 5: 容疑者ショートリストを作成する
logSection("S05", "セクション 5: 容疑者ショートリストを作成する", "Stories L2"); %[output:2ed93b10]
%[text] 法科学同定レポートでは、Tanimoto スコアと主要物性を持つ上位候補を列挙し、毒物学者が臨床症状プロファイルと照合できるようにする。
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
disp(sl_table); %[output:21270678]
%[text] 未知物質と上位候補の物性比較
TOP_MW   = sl_mw(1);
TOP_LOGP = sl_logp(1);
TOP_TPSA = sl_tpsa(1);
logInfo("物性比較: 未知物質 vs 上位候補"); %[output:40289189]
logInfo("  %-10s  %8s  %8s  %8s", "指標", "未知物質", "上位ヒット", "差分"); %[output:958771fa]
logInfo("  %-10s  %8.1f  %8.1f  %8.1f", "MW (Da)",   desc_unk.MolWt, TOP_MW,   abs(desc_unk.MolWt - TOP_MW)); %[output:9a6bbf37]
logInfo("  %-10s  %8.2f  %8.2f  %8.2f", "LogP",      desc_unk.LogP,  TOP_LOGP, abs(desc_unk.LogP  - TOP_LOGP)); %[output:4eef76ed]
logInfo("  %-10s  %8.1f  %8.1f  %8.1f", "TPSA (A^2)", desc_unk.TPSA, TOP_TPSA, abs(desc_unk.TPSA  - TOP_TPSA)); %[output:55c8b9fc]
%[text] 信頼度の表明
topScore = id_result.Scores(1);
if topScore >= 1.0 - 1e-6 %[output:group:2688abc2]
    logInfo("同定: フィンガープリント確定一致 (T = %.6f)。", topScore); %[output:6edc8818]
    logInfo("  MW と LogP の差分はともに ~0 のはず（同一化合物）。"); %[output:9613e6b4]
elseif topScore >= 0.85
    logInfo("同定: 非常に近いアナログ (T = %.4f)。", topScore);
    logInfo("  完全一致ではない; 追加の分析データで確認が必要。");
else
    logInfo("同定: DB 内に近い一致なし (T_max = %.4f)。", topScore);
    logInfo("  未知物質がデータベースカバレッジ外の可能性 -- ライブラリを拡充すること。");
end %[output:group:2688abc2]
%[text] **読み方:** 上位候補が処方薬（IsDrug = true）なら、処方箋なしの所持は重要な意味を持ちうる。下に出る「処方薬・規制薬物が確認された」という表示は、DB の IsDrug が true のときに出るだけである。その物質が規制薬物（麻薬・向精神薬など）にあたるかは、国や法令で変わり、この教材では判定しない。
%[text] 上位候補の Ro5 は、物性（MolWt, LogP, HBD, HBA）を `emk.descriptor.calculate` で求め、`emk.filter.lipinski` に渡して確かめられる。未知物質は Ro5 に合格する薬物様の分子である。
%%
%[text] ## セクション 6: 判明
logSection("S05", "セクション 6: 判明", "Stories L2"); %[output:26e03d80]
%[text] セクション 4 の上位候補名が、すでに答えを示している。
%[text] 証拠品 FC-2026-0004 の正体は ...
REVEAL_IDX      = id_result.Indices(1);
COMPOUND_NAME   = ref_names_valid(REVEAL_IDX);
COMPOUND_SMILES = ref_smi_valid(REVEAL_IDX);
IS_DRUG         = ref_drug_valid(REVEAL_IDX) == 1;
logInfo("================================================="); %[output:914be905]
logInfo("法科学同定結果 -- FC-2026-0004"); %[output:1422ca04]
logInfo("================================================="); %[output:19f4a39b]
logInfo("  化合物名        : %s", COMPOUND_NAME); %[output:66767eb2]
logInfo("  Tanimoto スコア  : %.6f", id_result.Scores(1)); %[output:5f6dcae4]
logInfo("  SMILES（参照 DB）: %s", COMPOUND_SMILES); %[output:37440ca8]
logInfo("  処方薬          : %s", string(IS_DRUG)); %[output:0b8eb9c4]
logInfo("-------------------------------------------------"); %[output:34bae39e]
if IS_DRUG %[output:group:96bbda22]
    logInfo("ステータス: 処方薬・規制薬物が確認された。"); %[output:1996b9f0]
    logInfo("  有効な処方箋なしでの所持は違法となる場合がある。"); %[output:691997a6]
end %[output:group:96bbda22]
%[text] 正体を明かして確認済み化合物を可視化
mol_reveal = emk.mol.fromSmiles(COMPOUND_SMILES);
figure("Name", "法科学同定 -- 確定一致", "Position", [100 100 440 380]); %[output:35f05158]
emk.viz.draw2d(mol_reveal, Title=COMPOUND_NAME + "  (確定一致)"); %[output:35f05158]
%[text] **背景:** イミプラミン（FC-2026-0004 の答え）イミプラミンはプロトタイプの三環系抗うつ薬（TCA）。Roland Kuhn が Geigy 製薬（スイス、1957 年）で抗精神病薬をスクリーニング中にフェノチアジン類から発見した。
%[text] **作用機序:** ノルエピネフリン（NET）とセロトニン（SERT）の再取り込みトランスポーターを阻害し、シナプスのモノアミン濃度を増加させる。ムスカリン性・ヒスタミン性・α アドレナリン受容体も阻害 --これが抗コリン性副作用の原因。
%[text] **臨床適応:** 大うつ病（最初に承認された抗うつ薬クラス）パニック障害、小児夜尿症
%[text] **法科学・毒物学上の意義:** TCA は治療域が非常に狭い: 治療的血中濃度 : 150 - 300 ng/mL中毒濃度       : \> 1000 ng/mL致死量（概算） : 成人で 15-20 mg/kg過量投与の症状: ECG 変化（QRS 拡大・QTc 延長）痙攣・意識変容生命を脅かす心臓不整脈TCA 過量投与は処方薬関連死亡の主要原因であり、法科学毒物学において頻繁に遭遇する。
%[text] **構造的注記:** ジベンズ\[b,f\]アゼピン骨格 = 窒素 1 個を含む中央 7 員環に縮合した 2 つのベンゼン環。N,N-ジメチルアミノプロピル側鎖は抗うつ活性に必須。1 つのメチル基を除くとデシプラミン（活性代謝物）になる。
%[text] **TCA クラスの関連薬:**
%[text] - デシプラミン（イミプラミンのデスメチル代謝物。法科学 DB には無い）
%[text] - アミトリプチリン（中央環が炭素で、側鎖は同じ N,N-ジメチルアミノプロピリデン）
%[text] - ノルトリプチリン（アミトリプチリンのデスメチル代謝物 -- 法科学 DB にも収録！）
%[text] - クロミプラミン（3-クロロ置換） \
logInfo("背景（イミプラミン）:"); %[output:0198e7b7]
logInfo("  プロトタイプ TCA、Roland Kuhn（Geigy、1957 年）が発見。"); %[output:67535472]
logInfo("  作用機序: NE と 5-HT 再取り込み阻害。"); %[output:99ff5ef0]
logInfo("  治療域: 150-300 ng/mL; 中毒 > 1000 ng/mL。"); %[output:71452322]
logInfo("  TCA 過量投与: QRS 拡大・痙攣・心臓不整脈。"); %[output:08f764d6]
logInfo("  DB 内の関連 TCA: NORTRIPTYLINE (FC032) -- アミトリプチリンの代謝物。"); %[output:5c2bbb0a]
%[text] **近縁の TCA との比較:** DB には NORTRIPTYLINE (FC032) も収録されている。ノルトリプチリンは
%[text] 三環系抗うつ薬（TCA）だが、イミプラミンの代謝物ではない（イミプラミンの代謝物はデシプラミン）。
%[text] ECFP4 の Tanimoto 類似度は、イミプラミン対ノルトリプチリンで約 0.26 と低い。
%[text] イミプラミン対デシプラミンでも約 0.61 にとどまる。構造が近い化合物どうしでも T は 1.0 から
%[text] 大きく離れる。T = 0.7 でも同一とはみなせないので、同定には T = 1.0 の一致と、保持時間や精密質量などの独立した証拠が要る。
%[text] 一方、イミプラミン対カフェインは約 0.10 で、全く異なる構造の水準である。
%[text] イミプラミンは 7 員環に縮合した 2 つのベンゼン環（ジベンズアゼピン骨格）を持つ。
%%
%[text] ## セクション 7: MACCS キーによるクロスバリデーション
logSection("S05", "セクション 7: MACCS キーによるクロスバリデーション", "Stories L2"); %[output:33d8a29e]
%[text] **概念:** 2 種フィンガープリントによる確認。1 種類のフィンガープリントだけでは、まれに 2 つの異なる分子が同一のビットパターンにハッシュされる（フィンガープリント衝突）ことがある。2 番目の独立したフィンガープリント型によるクロスバリデーションでこのリスクを排除できる。
%[text] ECFP4（Morgan、radius 2、2048 ビット）: データ駆動型ハッシュ各原子周辺の局所環境を 2 結合半径まで捉える。小さな構造変化に敏感。
%[text] **MACCS キー:** ルールベース・166 個の専門家定義ビット各ビット = 特定の構造特徴の有無。ビット 125: 芳香族環の存在ビット 160: アミン（環外 N）解釈しやすく、軽微な置換基の変化には敏感でない。
%[text] **クロスバリデーションプロトコル:**
%[text] - ECFP4 T = 1.0 かつ MACCS T = 1.0 --\> 最大信頼度
%[text] - ECFP4 T = 1.0 だが MACCS T \< 1.0 --\> さらに調査が必要
%[text] - ECFP4 T \< 1.0 かつ MACCS T = 1.0 --\> 構造アナログが見つかった \
logInfo("MACCS キーによる同定のクロスバリデーション..."); %[output:10110d24]
%[text] MACCS フィンガープリントを計算
fp_unk_maccs   = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol_unk);
fp_top_maccs   = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol_reveal);
%[text] 両フィンガープリント型からの Tanimoto スコア
t_ecfp4 = double(py.rdkit.DataStructs.TanimotoSimilarity(fp_unk, emk.fingerprint.morgan(mol_reveal)));
t_maccs  = double(py.rdkit.DataStructs.TanimotoSimilarity(fp_unk_maccs, fp_top_maccs));
logInfo("フィンガープリントクロスバリデーション:"); %[output:676f555c]
logInfo("  ECFP4（Morgan r=2、2048 ビット）: T = %.6f", t_ecfp4); %[output:368b4c8d]
logInfo("  MACCS（166 専門家ルール）        : T = %.6f", t_maccs); %[output:246a658d]
if t_ecfp4 >= 1.0 - 1e-6 && t_maccs >= 1.0 - 1e-6 %[output:group:4501c5b5]
    logInfo("クロスバリデーション: ECFP4 と MACCS の両方が同一フィンガープリントを確認。"); %[output:581f3ed8]
    logInfo("  同定信頼度: 最大。"); %[output:0893110b]
elseif t_ecfp4 >= 1.0 - 1e-6
    logInfo("クロスバリデーション: ECFP4 は確認; MACCS は軽微な差異を示す。");
    logInfo("  フィンガープリント衝突の可能性は低いが -- MS/MS データを確認すること。");
else
    logInfo("クロスバリデーション: フィンガープリントが異なる。同定を再検討すること。");
end %[output:group:4501c5b5]
%[text] DB 全体に対して MACCS ベースの同定検索を実行
logInfo("MACCS 同定検索を %d 化合物に対して実行中...", nRefValid); %[output:55fca195]
maccs_fps = cell(1, nRefValid);
for i = 1:nRefValid %[output:group:999c96c3]
    mol_i      = emk.mol.fromSmiles(ref_smi_valid(i));
    maccs_fps{i} = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mol_i);
    logProgress(i, nRefValid, "MACCS"); %[output:979a91b9]
end %[output:group:999c96c3]
maccs_result = emk.similarity.rankBy(fp_unk_maccs, maccs_fps);
MACCS_TOP_IDX  = maccs_result.Indices(1);
MACCS_TOP_NAME = ref_names_valid(MACCS_TOP_IDX);
MACCS_TOP_T    = maccs_result.Scores(1);
logInfo("MACCS 上位ヒット: %s  (T = %.4f)", MACCS_TOP_NAME, MACCS_TOP_T); %[output:1544c3c7]
%[text] 一致チェック
if strcmp(MACCS_TOP_NAME, COMPOUND_NAME) %[output:group:24581afb]
    logInfo("一致: ECFP4 と MACCS の両方が同一化合物を同定。"); %[output:212d6816]
    logInfo("  最終結論: %s -- 確定。", COMPOUND_NAME); %[output:436a8dec]
else
    logInfo("不一致: ECFP4 上位=%s、MACCS 上位=%s。", COMPOUND_NAME, MACCS_TOP_NAME);
    logInfo("  追加の分析データで詳しく調査すること。");
end %[output:group:24581afb]
%[text] **検索の頑健性と DB の限界:**
%[text] - ECFP4 の代わりに AtomPair（原子型のペアと距離）で検索しても、同じ上位化合物が得られる。指紋の種類が違っても同定が一致すれば、結果への信頼が増す。
%[text] - DB に収録された物質（例: FLUCONAZOLE）を問い合わせると、1 位は T = 1.0 になる。2 位以降は、トリアゾール環のような部分構造を共有する化合物である。
%[text] - 未知物質が DB に無いと、上位スコアは T \< 1.0 にとどまり、上位ヒットは同一化合物ではなく構造アナログである。これが「データベースカバレッジのギャップ」で、法科学 DB は新規物質に対応するために定期的な更新が要る。 \

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:978e0264]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]  --- S05 | セクション 0: セットアップ  [Stories L2] ---\n","truncated":false}}
%---
%[output:911d4879]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:426f959a]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]  S05: セットアップ完了\n","truncated":false}}
%---
%[output:7540b32a]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]  --- S05 | セクション 1: 未知化合物  [Stories L2] ---\n","truncated":false}}
%---
%[output:629a67ba]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]  未知化合物 -- 証拠品 FC-2026-0004\n","truncated":false}}
%---
%[output:25d98242]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]    分子量          : 280.4 Da\n","truncated":false}}
%---
%[output:50c5642f]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]    LogP            : 3.88      （親油性 -- オクタノール\/水）\n","truncated":false}}
%---
%[output:97e3a914]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]    TPSA            : 6.5 A^2  （極性表面積）\n","truncated":false}}
%---
%[output:3cb3001e]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]    HBD             : 0        （水素結合供与体数）\n","truncated":false}}
%---
%[output:49282ba0]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]    HBA             : 2        （水素結合受容体数）\n","truncated":false}}
%---
%[output:651696d1]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]    回転可能結合数  : 4\n","truncated":false}}
%---
%[output:9252ffa3]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]    環数            : 3\n","truncated":false}}
%---
%[output:09117121]
%   data: {"dataType":"text","outputData":{"text":"[07:28:18][INFO]    ECFP4 ON ビット数: 29 \/ 2048 (密度 1.4%)\n","truncated":false}}
%---
%[output:78518721]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAbgAAAF8CAYAAAC9s64RAAAQAElEQVR4AeydCbxV497H\/xtJiEqUuqhMDcoUpUhlJmWq6yLCNU+hq7iGMlyZrnSN8XJS15SxQRGKEpkylItIhkQqIRLh3d\/ntE7r7LP3Ofvss4e11v759Oy11rOe8fsc+7ef6f+s9af+EwEREAEREIEIEljL9J8IiIAIiIAIRJCABC6CjZq3KikjERABEQgwAQlcgBtHRRMBERABEcicgAQuc3aKKQIikDkBxRSBnBOQwOUcsTIQAREQAREoBAEJXCGoK08REAEREIHMCaQZUwKXJigFEwEREAERCBcBCVy42kulFQEREAERSJOABC5NUMUVTLUVAREQgfATkMCFvw1VAxEQAREQgSQEJHBJoMhLBEQgcwKKKQJBISCBC0pLqBwiIAIiIAJZJSCByypOJeYRaNGihXeb8ppOmGSRE+MlPieL4\/n5w\/rvvffe1XvnXRP9ved0r4nppBtP4TIjIN6ZcSt8rOyWQAKXXZ5FmxpfKH4HCP+zd4+\/33n+3pV33r3\/in9NHenNmzevLBnu8SvzqOKGsMSpIlhar0krmfNHTnzvf5fOvT9+YnjvXaI\/z947rjz7HX6e8\/tXdV9ZnEzfkWdlcXkvV9wEJHDF3f5Zqz1f\/H5Hwv5n7x5\/HF9Mfj\/\/Pe+9Z648e4543n1l18RwPCemRXz8eMd9ovP8vSvvuU90+GfiyDvReemQR+I7\/Lz3VV0J64\/PsxeHe+8d954\/V569d1x5xh\/HPX6e4xn\/qhzhUsXJ9F1Veeq9CEBAAgeF4nGBqSlfeNUtjPdlWFk8wuC89LnH8cw1mfO\/I23C4Ifjmavn5z37r9xn0\/nz8qfrlcPvl+w+VXzCJr7zp5n4jvCeS\/aOuN77VNfEeMTBj\/BceeYexz1+3HPlmXsc9\/hx7zme8feedRWBRAISuEQieq42Ab5oEh2JJPp5z4nv\/M\/cp3KVfZl5aRMG56XBPY5nrsmc\/513z9XviOd\/LtR9ocvhceZaKAbKVwTSJSCBS5eUwqUkwJeu3\/kD+v29e95791z9z9xn4kgHl0ncquLk6sucdP2uqnL43\/vj+e8Jk8iB94l+hEt0iWES47Vo0cII4znekwbXZI53uXLkRzlylb7SjQYBCVw02jEwtfB\/8fAFxHMQCkc5KnPJykh4\/KkHV569e55r6kjL79JJjzIQzh\/Pf887vyM87\/1+6dwni5cqHfyTuXTyySRMsrJlko7iRJ+ABC76bZy3Gib74uGLD\/9UheBdVWFSxa2uP\/kkc4npUCYcYRPf8VzZO94HxWVazkzj5bPelNFz5Ms9V7nAEihIwSRwBcEerUz5csGlEgT8eY9LVXMvTKr3+fSnLDh\/npQ90c\/\/Ppv35EN+iWnix7tE\/2TPqcISn3deHO7xS\/Xs+ROGsN5zutfEeKSBH\/G58sw9jnv8uOfKM\/c47vHjnqvfeX5c5UTAT0AC56eh+4wIeF82lUVOFsb\/pZUYl3eeS3yXzjNx0wmXbhjKT1jS9e55zpUjD\/LyO\/zSyY84hOPqd\/jhSMfz5x4\/HH7elXvP4YcjrOfHlWf8q3KEIzyOe394nvHHcZ\/uO3843YtAKgISuFRkQuYftuKm+kKjHnzRJTr8UznCkp7fJQvrf++\/TxY2mR9xyIt33OO8Z\/yqcoTHES6deITxO+Kl4\/xx\/Pf+uJ5\/Mj\/vnXdNFcbvX9V9srS8OJm+88f37uGL8551LW4CErjibv+c1Z4vrcoSr+p9deOSXqLzp5H4LvHZH9Z\/TzjvOfHe\/+yFSXUlrOdShZF\/zQl4jLnWPDWlEHYCEriwt6DKLwI1JqAERCCaBCRw0WxX1UoEREAEip6ABK7o\/wQEQAREQAQyJxDkmBK4ILeOyiYCIiACIpAxAQlcxugUUQREQAREIMgEJHBBbh3KJicCIiACIpARAQlcRtgUSQREQAREIOgEJHBBbyGVTwQyJ6CYIlDUBCRwRd38qrwIiIAIRJeABC66bauaiYAIiEDmBCIQUwIXgUZUFURABERABCoSkMBVZCIfERABERCBCBCQwBWsEZWxCIiACIhALglI4HJJV2mLgAiIgAgUjIAErmDolbEIZE5AMUVABKomIIGrmpFCiIAIiIAIhJCABC6EjaYii4AIiEDmBIonpgSueNpaNRUBERCBoiIggSuq5lZlRUAERKB4CEjgst\/WSlEEREAERCAABCRwAWgEFUEEREAERCD7BCRw2WeqFEUgcwKKKQIikDUCErisoVRCIiACIiACQSIggQtSa6gsIiACIpA5AcVMICCBSwCiRxEQAREQgWgQkMBFox1VCxEQAREQgQQCErgEIJU96p0IiIAIiEB4CEjgwtNWKqkIiIAIiEA1CEjgqgFLQUUgcwKKKQIikG8CErh8E1d+IiACIiACeSEggcsLZmUiAiIgApkTUMzMCEjgMuOmWCIgAiIgAgEnIIELeAOpeCIgAiIgApkRkMDBTU4EREAERCByBCRwkWtSVUgEREAERAACEjgoyIlA5gQUUwREIKAEJHABbRgVSwREQAREoGYEJHA146fYIiACIpA5AcXMKQEJXE7xKnEREAEREIFCEZDAFYq88hUBERABEcgpgYgLXE7ZKXEREAEREIEAE5DABbhxVDQREAEREIHMCUjgMmenmBEnoOqJgAiEm4AELtztp9KLgAiIgAikICCBSwFG3iIgAiKQOQHFDAIBCVwQWkFlEAEREAERyDoBCVzWkSpBERABERCBIBAIq8AFgZ3KIAIiIAIiEGACErgAN46KJgIiIAIikDkBCVzm7BQzrARUbhEQgaIgIIErimZWJUVABESg+AhI4IqvzVVjERCBzAkoZogISOBC1FgqqgiIgAiIQPoEJHDps1JIERABERCBEBEInMCFiJ2KKgIiIAIiEGACErgAN46KJgIiIAIikDkBCVzm7BQzcARUIBEQARFYQ0ACt4aF7kRABERABCJEQAIXocZUVURABDInoJjRIyCBi16bqkYiIAIiIAJxAhK4OAT9EwEREAERiB6B\/Alc9NiFrkYvvfSS\/fLLL6ErtwosAiIgApkQkMBlQi1kcSZMmGANGza0vffe2zbaaCO7+OKLQ1YDFVcEREAEqk9AAld9ZqGJsWTJEjvrrLOsV69exj0F\/+2332zo0KF24IEH2v\/+9z+8wuBURhEQARGoNgEJXLWRBT\/CqlWrbMSIEdayZUu7\/fbbLRaLud7bu+++a8cee6zrzT3zzDPWrl07O+2002zx4sXBr5RKKAIiIALVJCCBqyawoAd\/7rnnbOeddy4Trn322cfeeustmzp1qrVt29ZGjx5tH330kZ177rmuKgjh9ttvb7fccov9\/vvvzk8fIhApAqpM0RJYq2hrHrGKI1p9+vSx\/fbbz2bPnm3bbrutPfLII4bgIWz+6tavX98J2nvvveeGKpcuXWr9+\/e39u3bGwtR\/GF1LwIiIAJhJSCBC2vLrS73smXLbNCgQW64ccyYMbbhhhvaFVdcYYhX7969V4dKfmkZH8KcOHGijR071lq0aGFvv\/22G8o89NBDDTd\/\/vzkEeUrAiIgAiEgkAWBC0EtI1jEP\/74w+6\/\/35jePG6664zFo\/07dvXPv74Yxs8eLDVrl27XK2Zl0u1RQAxY8HJsGHDrG7dujZ+\/HjnWrdubYjn8uXLy6WlBxEQAREIAwEJXBhaKaGMU6ZMcfNsJ5xwgi1atMi6du3q5tkQvEaNGiWENnvhhRds1113tauvvrrCO89j3XXXtfPOO88++OADQyhxCCLi2TLe0yPtP\/\/80wuuqwiIgAgEnoAELvBNtKaA9M6YZ+vevbuxInKLLbawkSNHGoK34447rgm4+o7whx12mLHQhPBPPvmk0ZNb\/TrppUmTJq5niKDNnDnT9thjD1uwYIEhph07djT8kkbM0FPRREAERCBXBCRwuSKbxXR\/+uknY9iRxSLMs22wwQZuno2FJccff3yFnLzwO+ywgz311FPmhX\/jjTdsnXXWqRA+lcduu+1mL7\/8shPRxo0b22uvvWadOnUy8vzmm29SRZO\/CIiACASCgAQuEM1QsRDMseHoSW2zzTY2ZMgQW7lypRs+pGeG4K233nrlInrht956axf+119\/rTR8ucgpHmKxmBM08mTxSq1atWzUqFHGsCXDl5QpRVR5i0COCSh5EaicgASucj4FecswYOfOnQ3H0ODXX39tu+++u+tNIXiN472pxIIRh94V4eldVRU+MX5Vz\/QCEVVvdaZ\/9SamwKqKr\/ciIAIikG8CErh8E68kvy+\/\/NL1lpj3evXVVw3XtGlTN0TIPf6J0f1xELm\/\/OUvlYZPjF\/dZ29\/3eTJk61NmzZu03iPHj3c\/rv333+\/uskpvAiIgAjkjEBlApezTJVweQI\/\/\/yzm2Pbbrvt3PBfnTp1bODAgc6xqpE5r1gsVi6SFwfBYcjQi8Ny\/2Thy0XOwsO+++5rs2bNMrYWbLzxxm5D+U477eRWYv7www9ZyEFJiIAIiEDNCEjgasavRrFZds+ikVatWrk5M5blszmbnhAGkXFs3PZnkhiHOTB\/nMTw\/rjZvmc+jq0Fn3zyiTP9xRzg8OHDjTlAmf7KNm2lJwIiUF0CErjqEstS+Ndff9323HNPY9n\/559\/7vapYSYL81pbbbVV0lwS42Baa9q0ac4kV6o4SRPKsucmm2ziTH9Rvr322ssZb+7fv7+bN5w+fXqWc1NyIiACIpAeAQlcepyyFuqrr75yhpDZUzZjxgxj39ldd93lluAjeMkyYh8aw44dOnQwfxzm3FiIkixOIfww8oxIY\/qrWbNmbvN5ly5dykS8EGVSniIgAsVLQAKXp7ZfsWKFsaye5fVY8Gc\/Ghb9mWM79dRTba21yjcF4XHEYQiTeTa2BTA3lypOnqpSZTaY\/pozZ44xxMrqS28YllWYDMNWmYACFDsB1b8SAvyIPOKII9y2oUqC6VWcQPlv1biH\/mWXAHNmDz\/8sHl2HX\/88Udj1SEixTwVth8Tcxw3bpwLnxjHE41kcRLTKPTz+uuv7xbJsOgFs1+INXv5WEhTUlJS6OIpfxEIJQFGRw444AB74oknjJGfUFYij4WWwOURtrISAREQARHIMQFf8hI4H4xs39ITq1evnh199NE2f\/58ZyD5xRdfNPybN29eIbs333zTmLPq2bOnC0+cXXbZxSqLUyGRgHmwL4\/N6Rh8xl7mF198YSeeeKI1aNDAsI0ZsOKqOCIQWAKjR4+2o446yhjmP+OMM+zss88ObFmDUjAJXA5b4phjjjH2hDG\/xvwTqwwRsMQsFy5c6BaesIiEVZENGzZ0+8vYY4b9x2RxEtMI+rN34sG9995ra6+9tn333Xd25JFHOkPOQS+7yicChSZw6623OoPnHIvFPPztt99eYd6+0GUMYv4SuBy2CpuxSZ5JYew48sXOs+ewFck8nLfwBCFk4Qn7ythfhkuM48Ut3DXznKkfvbe5c+daLBYzT9j9+AAAEABJREFU9s19++23mSeomCJQBARYaHbOOecY8\/k33nijW7xVBNXOShUlcFnBmDwRzljjDcfacPU7hilZHdm\/f3\/Xy2PhCQsyELyNNtrIHzRy9wzPegeysjI0chVUhUQgCwQQtPPPP98GDRrkRj3uueceu\/DCC7OQcvEkIYHLYVuzRJ7kvSv3OI6gYZ5t3rx51q5dO3v++efdvBwWQHhfDI65SerpXbmXiz4B1TA9Aozu\/O1vfzOmKfgxiAGIk046Kb3IClVGQAJXhiL7N\/wCI9VYrLwdSTZns3H7jjvucJuhu3fvTrBIOnqmWFzhRAR\/BVOx8YfRvQgUIwGmNnr16mVsL8L03vjx4419b8XIoqZ1lsDVlGCG8UeOHGmnn366G3rIMIlQRHv33XeN1aFMjoeiwCqkCBSQAIuv9t9\/f5s0aZI1atTImL\/HsHkBixSgrKtfFAlc9ZmlHUO9FHMT4wCLxcr3YsUGKnIisIYAoxzdunVz5z5iWxZxw\/zdmhC6qy4BCVx1iSm8CIiACGSZwMcff2wcWPzOO++4cxaZp8fqT5azKbrkJHA5bPKQ9VJyQiIVg1T+OSmEEhWBABOYM8esT58tbeXKRrbbbrvZ1KlTrWnTpgEucXiKJoELT1uppCIgAhEjMG2a2Z57ms2ata516zbJpkyZYhh6iFg1C1YdCVwO0auXojm4HP55BStplaZaBCZMMMMdeKDZsmVmhx1mds89G1vilqJqJarAFQhI4CogkUc2CUjks0mzONP66aefIlXxBx4wO\/zwUvfzz2YnnGA2ZozZeutFqpqBqIwELofNoC\/31HDFJjUbvVlD4NJLL3WGuTfZZBNn0YMT4r2\/nTWhwnN3221mffua\/fZbqRs40Oy++8zWWSc8dchBSXOW5Fo5S1kJp1wiX0xovC+jWKz8NoFiYqC6ZkYA+63XXHONYdVj6dKlhk3Gvfbay7D4gwkrFmP8\/vvvmSVegFjXXWfGAQB\/\/ml2\/fWlbuhQM\/2vYTn7TwKXM7RKuDICEr7K6Ogd1vOvvvpqB2KPPfaw5557zjBEzurCTz\/91DBhxZ6xzTbbzPr06WMcycRhwi5CwD4QtAsusHgP1Gzttc3uvtvsH\/8odQErauSKI4HLYZMG5Us8h1WsMmkxqBKRAiQQoKfmWc+\/4YYbbMaMGbbPPvsYhsi\/\/PJLmz17ttG723XXXY2e3Zj4BNYJ8YksxG6\/\/fZz4TiCKiHZgjyuWmWGCcmbbzarXdvs4YfNTj65IEUpykwlcEXZ7IWvtISv8G0QtBJwfBIHefqt5w8YMKBCMdu0aWODBw+2N954wzBYTm8Oc1ar4mpCT69\/\/\/7GQbvYQCUcp3RUSCQPHiwg6dXLrKTEbMMNzcaNMzvyyDxkrCzKCEjgylBk\/0Zf4qm3CWSftlLMDYH8pMo82zHHHGN33nlnvKdT29K1ns\/RS+edd55NnjzZ6N2NGDHCMPDNUVXYQB0yZIi1bdvWOnVaapdcYvbaa\/xN5r5Oy5aZHXCA2dNPmzVoYPEhVrN45zL3GSuHcgQkcOVw6CFfBCT++SId7HzYAoDzW8+fMGFCRtbzMU58yimnxHtK42zx4sX26KOPWt++fa1jxx72yisN7NprzTp0MGvUyOz440t7VPSqVq7MLqNFi8z23tts+nSzLbe0+BBrab7ZzUWppUNAApcOpQzD6EucX8t\/OnqxWMxd9SECHgHPcn6i9Xzm27wwmV7ZMH1kfDyQxScvvvikYTGEJfnbbWfGIfKjRpn17Fnq6GEdeqjZ\/febLVtWeY6I5NZbm916a8VwbAHg3frrm9WrZ9ayZanIbb99xbDF4lPoekrgCt0CRZq\/xL9IG351tbGc37Vr13jvZoZzubSez8pFzGGxJP\/DD81mzzbjvnNnM9yKFWbjx5vbcN2woTnTWbfcYvbFF6sL67ssXWrxeT8zxHL+fN+L+O1335W+q1PHbOxYc6K6xRbxF\/pXMAISuByi15e4enA5\/PMKbdIs82c\/G2cFtmrVynBs4M6X9fw2bUoFiiFE3Pz5ZnfdZfG5O3PL+F9+2ax\/\/9LhRcIOHmz25pv8LZcir1\/frEkTM5b+l\/pU\/Nx4YzPEsuIb+eSTgAQun7SznVeI05P4h7jxalB0lvjvGe9OcTwMlvM58wzHqscaJFujqMyTnXqqxefuzBYuNGP48qijSlc+vv++2ZAhZu3bm02cWJoNVkfoAT7xRGmcUl99BpGABC6HraIvcX71ag4uh39ioUp65syZtvfee9tXX31l3bt3t+effz7ey2noXFAqwnzccceV2oZkro6hy1NOMWve3Kxr1zWljE\/vWbduZuecYxYxU5lrKhmBOwlcBBoxjFWQ+Be81fJaAFZGYnmEjdmHHXaY8Vy3bt28lqG6mWH8+JBDzEaMKJ1bY\/GIPw0WmsS12q680u+r+yARkMDlsDX0Ja4eXA7\/vEKT9AMPPGCHH364rVixwvr162dYHlkP9QhNDZIXtHVrs\/79zbBS8r\/\/JQ8j38ISkMAVln\/R5i7xL46mv+2229xetN9++80GDhxo9957r63DJFZEqn\/55WaNG1e+4CQiVS1fjZA8SeBy2FD6ElcPLt0\/r4suushw22yzjWF2aqK3oiHdBAIYDpuSZ599tjtV4\/rrr7ehQ4daLBYLYEkzLxImuOjBTZpk9uyzmaejmLkhIIHLDVelKgIiIAIiUGACErgCN0Dy7KPvq97tmja+Od4FuPHGGw33ySefuNWFBx98sHl2FjEgzBDfmhjBvqNtL7jgAhs0aJCtvfbadvfdd9s\/OB8m2MXOuHSsqIw3l9vYnXEiipgTAhK4nGAtTZT\/0bmLxaI1LEOd0nViUDkphvEQAy8UZqpatmxpHP0yf\/58Gz58uHEETJMmTezEE0+0J5980n7GTL0XIWBXLPqfdNJJhmjXrl3bHn74YTu5CM6HwfJJBNbNBOyvqebFkcDVnGHKFPTlnhKNm5fhbSxWnOLPSdSnn366eb2ce+65x3D01jjehfPMOA6Gc89at27tjAeXlJS41YibbLKJEz3OR8PkFRz9rlD3CG\/Pnj2Ncm4Yn5waN26cYQ+yUOXJRb701C67rGLK8alTe+ihUhNga+lbtSKgAvmoKQoEvliylchXbGmOhjn22GPtrrvuKnc0DD0fL\/Ra8W9JDvQcPHiwzZkzxxi65Nyzzp07G\/ERQs49a9q0qXnnnn3wwQde9Lxfly1bZgcccICxOKZBgwZG+eh55r0gOc7Q29ztz+b7782eecYMs14DB5oV6W82C+J\/Ergctoq+3FPDLVY2\/qNhNt54Y3eO2RFHHJEa1Oo3LVq0MM49w2bjN998YyNHjrTevXtbnTp1zDv3DJuOW2+9dVk4j\/HqJHJ2oRfZLf7NT9m23HJLZzy5A+fS5CzHYCXMRu8DDzT773+DVa7MShOtWBK4aLVn4GrjfcnGYrHAlS3fBfKOh5k0aZJxdtmUKVMMo8PVLUfDhg3t+OOPd4eCLlq0yMaOHWunnnqqm7ebN2+em7cj3caNG7twDBXS66tuPumEZ56wS5cu9vbbb1vL+NwhIrd9kZ0Ps8cepaReeaX0qs\/gEJDA5bAt9OWeGm6xsaGX07VrV9e7yebRMOuvv74deuihbrgTG4\/Tpk1zG6q33XZbQ\/xGjRplzIsxbEg4zkf7\/vv4mFrqpkn7DUOnGE6eO3euGybFaPIWRXg+TKdOpcgQuN9\/L73XZzAISODy2w5Fl1uxCVmyBk48HoZeTi6OhmFJPoLDhuqPPvrIsNzPPfN2LAAZP368nXDCCcYiFcKxSOXLL79MVuQq\/V577TVnOHnBggWGcGM4edNNN60yXhQDNGli1qyZ2Q8\/mHH6QBTrGNY6SeBy2HKVfbkPGDDA+MWbw+wDnXRlbAJd8GoWDpFBTPzHw+TraJg2bdq43hyCisiyqKVHjx7GApaXX37Z+vfvb\/S4CIdjQQvzeVVVETFjO8OSJUusV69ebmHJRhttVFW0SL\/3enEzZkS6mqGrnASuAE327LPP2k033WT88j366KPt888\/L0Ap8pMlh1qyAnCDDTbIT4YByiXV8TAZF7EGERkWZZ6O+TiGSx955BFnIxKL\/u\/Hux24IUOGuKFGb0ELKyHZ1+bPFsPJBx10kC1fvtzN7z366KO2njaAmebh\/H8lwbmXwOWwLbxeSmIWCNuwYcOMvUJshGVynv1QfGkkhg37c7NmzYwvTHoN\/rp4bGKxmN87MvdPP\/2bHXXUGcbxMH369HG9HMQkCBVkPo4VmMzHMU83efJkt5rz3HPPtc0339zo7XkbzBs3buz23vH3yWrP4447zrCqQtiSkpJIGU6uSdt4AqceXE0oZj+uBC77TCukmPgreN1113VLudm31LdvX\/vll18MixYIHV863pd\/hYQi6PHHH39ErlajR5sddlgtq1t3up1zzkCj10ObB7Gi9L4w7oxjTu6LL74wFqowhI7hZ4YhsZ7C3+cTTzzhNuhjUYWwsVg0f5xk0k477mjxH6xmH39stmhRJinkPE5RZiCBy0Oz16tXz1ganpgV5pcQNIay9oj\/BGTCnkUAHTt2NPxwiXHC\/syiBpa4syCCPVx8idI7+Oyzz8JeNVf+224zO+EEi\/dyzHr2XN9uuWWos8foXobgg3ZhzvCGG26wuXPnuoUq9NwYYqYXjrhx5E0IqpLXInIC0G67cXqGGasp85q5MktJQAKXEk3NX\/zrX\/9yQzisYMN47jHHHGN8wSemvFv8\/wwm\/UeOHGkMCbFCrVN81hqHGLCxNzFO2J7Z4HzppZcaqwdZuk752eiMqNM7QOhYsMBKPxymrAgTJnfddWZnn136JXf99aVmm8LeyWHxyWOPPebm3LBWInFL\/RcZ\/1\/WvZTAOQyB+JDAZakZkiVz8cUXGxP6\/\/znP41fwA8++KCxCZYeS+J8WywWc5P2rLbD\/mCtWrUMhxgwdIkIrFy5Mlk2gfZjuHXMmDGGPcVrrrnGDccy\/4O9RcSN+R+GaakrG5bZq4VjdR+cmA8KdAXjhfvzT7MLLjAbNMjivTWzu+82i6Lx\/KDMIcaRB\/JffBDGlUsC5zAE4kMCl+NmYM\/R1Vdfbd5824oVK9x8G2aVGJ5EAPxFQAhZrv3ee+8ZDjHglzNf9u3atbMJEyb4gwf6\/vXXXzeGu1hkwUpRbCayNYIVfKzqY8iLuR84IHYsY2\/btq3hMDaMqNOzw6YhIsnihqBVeNUqs5NOMrv5ZrPatc0eftisCIznB60ZAlEeenBrxb9R43\/29uuvgShS0Rci3hxFzyAvADCKyxf5q6++asyxMVTJfBs2\/N55550KZcASBQ4xoJfDUBGbd9nHxBc+y7orRAqIB2J12mmnuXrOmDHDmGtEvJhTRPCSFbN+\/frO3BTbCnBY0mdZ+3rrrecM9yKS9Oqwx4gFjWRp5NuPU2t69jQrKSldYDBunBlng1W\/HIoRBQLxP+H4CEt165MAABAASURBVI1Z\/Desvf12FGoU\/jpI4PLchrvvvrt5823YI3zxxRdtl112ccOTLNlOVhx6ObNmzbJhw4YZ81bsT9ppp53cSsxsmV1Klm91\/fy90xEjRrj5R5aT03tFrOixpZsmlvQRRX4IsGJvhx12MOYiWb5OD6979+7GkO\/KlfEuVLqJZjHcsmVmBxxgNnGiWYMGFhdhs\/32y2IGSiqUBOjFUfD47zoucgUmIIErQAPwRc\/iEf98G3NtzM8xLJfMMC5zVPRe2DSNaLC8ni97rMcjAIVelMEGYubZGEr98ccfjZ4mwkbZajJ3Q8+O+jJc6\/XqGMbFUPGAAQOtadOYxTuLlqQTnLOW\/fprs27dzKZPN9tySzO+zIrIeH7OuEYh4ULMw0WBW67qIIHLFdk00mWjN\/NtDMkhCP65tqefftpwickwp4doML+FxXj2KfXv39\/oGWKSKTF8rp\/feustw5o8Bn3nz59vO++8s9ErRfCaN2+e1ey9Xh1DoHfccUdcZIbYkiVrW7yzaPEObXy+z2zkSDOGDrOasS+xeBXj9TV7+22zli1LRa7IjOf7aOg2kUCnTn\/Ghynftl9+uTfxlZ4LQEACVwDoiVmydB5BYK6NXtCHH35ohxxyiHOsKKTXlhgHIWHBBisPmzVrZp7QMFeVjz1lLAJhng1hZWMwwssQKsKL4CWWN5vP2D08\/fTTbfToE23OHDMOmWSY8OWXzfr1M9t8c3O9urj2ZjNbl9eee5rNnWvWvr3ZSy+ZFaHx\/KwyjVpi\/Oj59tt9bOzYkyNtgi8s7SaBq6ql8vieuTbO1UIomGvDsSeMFZcMT\/6AufKE8iCALLrAajxDd6w2RCTpGWIhJSF4jR8ZPqUH2TL+fzLzbAy3MoSICFNGNgrXOJNqJNC6del+swULzB55xGzffc3iI6SuV7frruaE6JZbzJYuTZ7o4sXmwjKXliwEyOkhImrxjrKRzz77mE2ZYlakxvOTYZLfagKxWMwtruKRBVZc5QpHQAJXOPZJc\/bPtSEaiIc33+aJCs\/+yJwJNjDejWFvGXvKWOwxZMgQt6malZv+sDW5p5eJ2DIkitgyrEqeCB5iXJO0axp3vfXMevc2mzzZ3JElcRxOgN580wxhatrUrE+f0sUg\/ry++MJcb4\/VkO++a4bzv0cAmeNjb9MDD5Tud2OnxoYb+kPpXgTWEMAqEU+v8EfDjVzBCEjgCoa+8owZ8sMhHlg2YXm9f1gw2a9DjmFB0FiAseOOOxp2BdmKwIpD5vkqzzH1W0TswAMPNObZODEaoWV+EMFjkUvqmIV5E+9c2tChFq+\/lfXq2CM\/Zoy5lY6tWplhdQTx8kpYp06pFRLPEonn77\/SY7vpptL9bn7\/Su71qggJYIGIakvgoFBYJ4ErLP+0cmcbAfNt7IljgzRndiF4zLexgToxkb333tsIw0KMhg0bxofTphgLNDCgmxi2smcWsDDsyLL8Z555xrBCz\/ApKxo5MqWyuEF4x8Zrr1cXn9a0iy4ya9TI7IMPzLA68ve\/rynlhReWLhhhZWRJyRp\/3YlAdQl06NDBbZFhugEzfdWNr\/DZIyCByx7LnKYUi8XiQ3C948Nv7xumvGrHv70rm29jLoyFGBjMZfiSuTI2TVdVSKyF0GvE0TtjKwJx2cfG4hcEbx0sy1aVUMDeb7ttaa+NIclHHy3dw+a3OMLy7r\/9zQyHma1vvw1YBVSc0BBgLhyrQ\/y\/xKKrjAuuiDUmIIGrMcL8JsB8GwtIsGrCfBtGjJlvYyM0gpdYmnr16sWH64YaG8UH0W1JDOB7ZgM5qzOZY8OxiZyFL8Rl0zW9QV\/wUN7WqmXO2sikSWaHHlq+ChhIxjGcyRxe+bd6EoH0CXjDlMmmEtJPRSFrSkACV1OCBYqP2Spvvo1fiyxIYchyn332cTYsE4vFykr23SX680zPjG0JmABjRSbbFnDMsbF1ATNhhIu6YyEK7oorzEpKSocso15n1S83BLTQJDdcq5tqEQtcdVEFM3zXrl1d74yjdjbddFN74YUXnOkv9qgt9q+iSFL87777Lj4XNcgQSBaNYDWE7QbMseFYJZkkWuS9WHXZrp3ZOeeY\/f575KurCuaAgCdw9OASDarnIDslmYKABC4FmDB5M0eG6S96YmwroOzsUcP0F3NpiWa8Vq1aZd57TIPxzHAnprWYr1t33XUNRzrF6JhiHD7cnPkvLKMUIwPVuWYEsOKDgXUWajEPXrPUFDtTAhK4TMkpXlETUOVFQASCT0ACF\/w2SruEDDHSY5s9e7axjH\/p0qXGYhFvmT8JPf\/882VDmN9++62xR45FJMznbbbZZgSRixPo0sWsb19z57zFH\/VPBKpNgGOxiMQwJVe5\/BOQwOWfec5zZGiSObXHHnvMGCrxNmq3aNHCWBXJ\/BpnzT311FOG4DEHZ\/qvAoEbbtCm7gpQ5JE2AW8eruKG77STUMAaEpDA1RBgkKMfccQRxrzasGHDzNsDV6dOHbePDpHDMkmQy5+PstWubRbXfVt\/\/Yq50aHF4gnv69at+F4+IlAZAW0VqIxOft5J4PLDuWC5sFiEzdlYPvn000\/ttttuM\/bRsVG8YIUKUMYYa\/7kE3NH7SQr1imnmH30kdnhhyd7Kz8RSE0AC0T8sGTrDSuWU4fUm1wRiKLA5YpVqNP97LPPXPk53sbd6KNKArffbtasmdlDD1UZVAFEoAIBfkQicmwTmDlzZoX38sg9AQlc7hkXPAeOuKH3hvkuzG8VvEAhKcCqVWb8Lhg7NiQFVjEDR4C9pIfHu\/+cYRi4whVBgSRwRdDIWDlhr1uzZs3K5uKKoNqZVdEXq1ev0oennzbDfFfpkz5FIH0CF198sT3++OPmzcelH1Mhs0FAApcNigFPgw3gFJHVlVzl0iOw1VZmWDRZvtzsxRfTi6NQIiACwSEggQtOW+SsJBK4zNFyECqxNUwJBbkqCOh1wAhI4ALWILkojgQuc6qewD35pNmff2aejmKKgAjkn4AELv\/M856jBC5z5O3bm\/3lL2YLFpi9\/Xbm6SimCIhA\/gmESuDyjycaOUrgMm\/HWMysR4\/S+E89VXrVpwiIQDgISODC0U4ZlxJ7lFg0r1u3rjVu3DjjdIo5oncw6rhxxUxBdReB8BGQwIWvzapVYuxQEqFly5YWi8W4LVKXebX32ccs\/vvA3nrLbP78zNNRTBEQgfwSkMDll3fec9PwZM2RY69y\/\/1L05kwofSqTxEQgeATkMAFv41qVEIJXI3wlUX2VlNqu0AZkqK6UWXDSUACF852S7vUEri0UVUakIUm66xjNmWK2bJllQbVSxEQgYAQkMAFpCFyVQwJXHbINmhg1qmT2W+\/mT37bHbSVCoiIAK5JRAMgcttHYs2dexPzps3z9Zaay3bZpttipZDtiquYcpskVQ6IpAfAhK4\/HAuSC6cIMBJAltssYWtn+xEz4KUKryZInANGvxhixf\/z\/jxEN6aqOQiUBwEJHARbuciGZ7MWwtuu61ZkyY72zPPtLZp06blLV9lJAIikBkBCVxm3EIRyxM49sCFosAhKGSPHge7Uo7VckrHQR8iEGQCErggt04Ny+YJnI7JqSFIX\/RDV5s1efLJJ32+ug0tARU80gQkcBFu3g8++MDVTgLnMGTlo2PHjs7k2fz582327NlZSVOJiIAI5IaABC43XAORqnpw2W8GVqQecsghLuGnZH3ZcdCHCASVQI4FLqjVjn65li1bZosWLbINNtjAmjZtGv0K57GG3jDlOFlfziN1ZSUC1Scggas+s1DE8Hpv2223nYwsZ7nF9t9\/f7ft4rXXXrMFHBSX5fSVnAiIQHYISOCywzFwqXgCF+b5t8BBXV2gOnXq2L777mt\/\/vmnTZD15dVUdBGB4BGQwAWvTbJSIglcVjCmTETDlCnR6IUIBIaABC4wTZHdgkjgssszMbWePXs6E2iTJ0+2H3\/8MfG1ngtOQAUQATMJnP4KREAEREAEIklAAhfJZjVTDy63DbvZZptZhw4dbOXKlfbcc8\/lNjOlLgIikBGBTAUuo8wUKT8E\/vjjD\/v444\/d6klWUeYn1+LLRfNwxdfmqnG4CEjgwtVeaZV2\/vz59ssvv7j9bxtuuGFacRSo+gR69erlImGX8vfff3f3+hABEQgOAQlccNoiayUJ\/PBk1mpa2IRat25t2267rS1ZssReeeWVwhZGuYuACFQgIIGrgCT8HhK4\/LXhQQcd5DI799xz7bLLLrNhw4bZqFGjbOLEicZGcM7k0ypLh0gfIpB3AhK4vCPPfYYSuNwz9nKg97bpppvarFmz7Oqrr7bzzz\/fjj\/+eDv44IPdIpQWLVrYRhtt5OZDGzRoYG3atLE999zTmL8j3HnnnWeDBw+2ESNGOIf5r+nTp9ucOXPsq6++MuZTvbx0dQT0IQJpE5DApY0qPAElcPlpK4TowQcftO+++84uuugiu\/LKKw3BOu644+zAAw+03Xbbzbbaaivz5kEJ9\/7779vLL79s48ePdz294cOH25AhQ+y0005zjv11e+21l+2www5uDhWrKdgSbdeunXXr1s169+5tZ555pust3nLLLTZ69Oiy3uL8+Nyreov5aXvlEg4CErhwtFO1SimBqxaujAIvX77c+vXr53pYl19+uV133XVOdBKHKD3RYdEPdivfeecde+GFF+zhhx+22267rUwUjz32WMMhjO3bty8Txl9\/\/dX15N577z2bOnWqPfroo3bHHXe43mL\/\/v2tb9++Zb3F5s2bu95i7dq1nTgiigjlFlts4QR37ty5GdVVkUQgrAQqCFxYK6JylxLgF\/zChQttvfXWM77YSn31mW0CzLl98skntssuu9igQYOqTB7RadKkiSE69MT69OlT1hNDFOmJ4Zi7e\/31180TRuxdLl261J09N23aNGPF5siRI404AwcOdALXo0cP69y5s7HoZfPNN7fffvutTBQZ6vzyyy\/tmWeeMW++sMrCKoAIRISABC4iDelVgy9HvhRZ3bf22mt73rpmkQDzZPfdd5\/7EXH\/\/fdbrVq1sph6xaTq16+fdO5u6NChRv6Uh+FSxIx5uxUrVhiiRm8RMTzhhBNcoggyC1\/cgz5EoAgISOAi1siPPfaYq9GyZcvcNb8f0c9t8eLFduqpp7qKIjAsGnEPqz94zyrKp59+2mbOnGmIyg8\/\/LD6bX4u9Ba9eTsWspSUlLiFLeR+7733cpETgaIgIIGLWDPzC54qaeMxFLLvWODx9ddfO8E455xzKmTw7rvvulWUhxxyiHXs2NG22WYb23jjjQu+ipIeJz16xI65wAoFl4cIRJCABC5ijXrYYYe5GiF0rOhzD\/rICoH\/\/ve\/NmbMGLcqsiTeK1prrYr\/+zCcyCpK5rt23313Y+FH3bp1Xf6ZrKJkLpW5u7Zt21rXrl3tyCOPtDPOOMMuvfRSNw\/n7y3OmzfPUvUWEVriYjvz3\/\/+tytP0D5UHhGF1h40AAAQAElEQVTINoGK\/4dmOwell1cCzLfgyPTWW291q\/W4l6sZAX4wsLCEVFjav\/XWW3Nbwe28885u+b83ROmJDsJCz4ke3pQpU5xQ3n777XbVVVeVbS1IJowsGGHR0OzZs+3FF1+0xx9\/3O6880675ppryvbceb1FykRvcd1117WzzjqrQtkuueQS15O866677Ntvv63wXh4iEDUCEriotWi8PvQu+AJkkzDLyFmZF\/fWvwwJsGjn73\/\/u7GakQ3aJ554YrVTQnT8PbGjjjqqQk8sWW+MvMkXgUt3FSXD0\/T8Egu54447ui0FP\/30kyHSie\/1LALhJZC85BK45FxC78uv9QEDBrgl43yZssou9JUqUAXoMfEjoWHDhs7aSL6LwbAni1kSLaCwyCXVKkqsqiQrJ0Ob+P\/nP\/8xLUSChFyUCUjgIty6119\/vZ188sn2888\/G3ulWDYe4ermpGrYkmS\/GYmzMbtx48bcBtrRW8QCSrJCsvCla3wu7\/vvv3dDncnCyE8EokJAAheVlkxSj1gsZsy30IPjCw37iHxhJwlalVdRvmeIt1+\/fsbmeayMsDk7CiDo3VOPm2++2f344V5OBKJIQAIXxVb11Yml4az+23\/\/\/Z11i\/32289Y5u4LotsUBG644QZ76aWXjLmzKM1Z8Tewxx572KJFi+yee+5JUXt5i0D4CUjgwt+GVdaAIStsGO66665u4zFix5L1KiMWcQCMIg8ePNitOkQEOAkgSjgwDk19EHHsXeJ4zolToiJQIAISuAKBz3e27MWaNGmStWrVyjDcy9JyVtPluxxhyI+l+Wy1wEDy6aefHkkbjr169TL21mHSi9WbuDC0jcooAtUhIIGrDq2Qh2UV4LPPPmsc4cIJ1EcffbRbZRnyamW9+PTc3njjDbdJm1MCsp5BABKMxWJlRqKvvfZaw61atSoAJVMRRKAcgRo9SOBqhC98kf\/yl7\/Y5MmTrVGjRu5MMvZ0sZgifDXJfonffPNNwzFsh5US9hPS881+TsFI8a9\/\/athlBt7mTiGsYNRMpVCBLJDQAKXHY6hSoUvNSzQ8+XNApRkNhVDVaEsFJatFKyUxDFE+Y9\/\/MO6dOmShZSDmwQLkKinV0KsqujHjkdD1ygQkMBFoRUzqAOnTT\/11FOGxQvPZFQGyUQmCnvdPvzwQ8NxrhrDlJGpXCUVYRvElltuaTgW1kyYMKGS0HolAuEiIIELV3tltbTdunWzhx56yNZZZx27\/PLLnfHerGYQksReeOEFYxM357rhRo4c6c56C0nxa1RM6nv++ec7u5YklMoCCu\/kRCBsBCRwYWuxLJeX1XT\/93\/\/55bDX3DBBcaXe5azCHRybIBnHhKbj\/TacO3btw90mbNdOM63w2222WbGgagIfnp5KJQIBJuABC7Y7ZOX0nEo5rBhw4wv+VNOOcWwhI\/LS+YFzoQjhT7\/\/HNjjyDzUbgCFynv2a+\/\/vqG805LwFB33guhDEUgBwQkcDmAGsYk+XJj8y8LLDDthcN6fRjrkm6Zx44d63qsfLmz2IbhOly68aMWjsVG9erVM3pwM2bMiFr1VJ+AEchHcSRw+aAckjywTk8PbsWKFYbjaJhZs2aFpPTVK+bixYuNYTlisddt++2357ao3UYbbWRnnnmmY8DfgrvRhwiEmIAELsSNp6KLgAiIgAikJiCBS80m3G8yKH0sFrM77rjDevfu7RwLMA488ED76KOPMkgt2FHOOOMM++abb6x79+521llnBbuweSwdC4023HBDZwTgrbfeymPOykoEsk9AApd9pqFOkc2\/o0ePNtwBBxzgLM4fdNBBtnDhwlDXy194DgnFasfGG29s9913n1tB6n9fzPebbLKJO0OQBUdYdClmFqp7+AlI4MLfhlmvAacP4B5\/\/HHr1KmTzZs3zziBYOnSpVnPK98JLliwwPr37++yveWWW9wGZ\/egjzICAwYMMNp\/zJgxkey9l1VUN5EnIIGLfBNnXkFWF7LSEMses2fPtoMPPtjCfAIBvZK\/\/\/3vxlFBPXv2NE4MyJxOdGNir5StI7\/\/\/rtdf\/310a2oahZ5AhK4yDdxzSrIkBUnEDRr1sxmzpxphx12mK1cubJmiRYoNtZKODKIUxVGjBhRoFKEI9uLL77YWbhhOPezzz4LR6FVymAQCFApJHABaoygFqVp06ZlJxA899xzhuWPsBnlZZiVL20Ys5CG0xS4l0tOoEWLFtanTx93nNJNN92UPJB8RSDgBCRwAW+goBRvm222MXpybAR+8MEH7eyzzw5K0aosB2Lcr18\/W758uTH0xib2KiMpgP3zn\/80jg26++67I7XISE1bPAQkcKFr68IVuF27dvbEE084Q8T0gq644orCFWZ1zmxloHf2+uuvG8OPDzzwgP3nP\/+xIUOGGNZZjjvuONtll10Mqyz0RFlYsjqqLlUQYO6Vzf6\/\/PKLDR8+vIrQei0CwSMggQtemwS6RF27drVHHnnEzc9ceeWV9u9\/\/7vG5cVqyldffWVz5syx6dOnO8d5dcz\/IEgYQMZmJL2v\/fbbz9q0aWNNmjSx2rVrGz3Krbfe2nbffXdjOwPnuSFsxEHoMMH1zjvvGFY62PZAeH+ByZu5ufnz5\/u9db+aAL04bjlSicU53MuJQFgISODC0lIBKie\/6tk\/xvDVhRde6PZNUTzsWH799dfGuWIIFefNEe7GG2+0Sy65xJnGOvLII41jeugNslqvTp06ztAvvasddtjB9tprL+e8VY4s6ac3Rg9i1KhRxhwg6bMv79dff3XC1bx5c+N8OwTsmGOOccOnHP+DOBIH48E\/\/PCDUR6GKSmr5yg\/w63FsufLq3e6V7juu+++Bj9+CKQbT+FEIAgEJHBBaIUQloGhv759+7qS33vvvW6uhr1Tm2++uethIVSsuDzppJMMC\/3XXnutMZfD3rqpU6fae++9Z+xJY\/gLkUPsED3ED4cQnnbaaU4YEUjyQKAYakTgEFIE1Rui5JgXhijpsdFzQxTpyVFOxJX9fEuWLDGOBnKFXv2BgWGEGn96kbjVr3RZTQB+3HLiROIPBPzlRCCoBCRwQW2ZEJSrpKTE9cYoKnvMuHJCOCLH8TM9evQwRBChYb6OL0jOm2NvHULF3jo2j\/\/888\/2xRdfGEOJWLLHYWnkzjvvNHpf9LJYuUmvbs8997RWrVoZqyA5qJU803Gc2E04xJKeH\/c40kKI2fpA+XD4y60hwA+Ozp07Gz8QtL1iDZfiuwtfjSVw4WuzQJX4+eefN4Tqyy+\/NESOOS16QW+88YalmkdjiBOhYi6tfv36eakPebZt29YoJ3N7\/kwvvfRSZ66LeSYcJw343+vezNtiwZwcvWYxEYEwEJDAhaGVAlzGWCzmhiSZQwtwMZ2AeV\/SDJeuWrWqrLg777yzM0WGlRZcMc81cTzSXXfd5X6slAGK37CAh6FkhpSZs4x76Z8IBJ6ABC44TaSS5JgAG5e32247Z1sTO4v+7Lx5JvxY0PLjjz9yW1SOYVpWqp5++unG8LC\/8sxTYpwaP4aTucqJQNAJSOCC3kIqX9YIcFICC15I8OqrrzY2gHOP69Kli1u9yeIY5gUTv+AJE3V32WWXueFmDn\/t169fueo+9NBDxsIePM8\/\/3wuciIQeAISuMA3kQqYTQIYWN5qq63cVgbmCP1p04vD4Yd5KuYTuQ+Fq0EhZ8yYYTj2NLJwh4VADEd6STIn6YkaK1t79erlvdJVBAJNQAIX6OZR4bJNoFatWuZ9Wf\/rX\/8qlzyHu+Lat2\/vDkNlD1+5ABF8YM6R3hqO0wOYp+zQoUO5mnIgLL03FgaxCKfcSz2IQIAJSOAC3DgqWm4I0Atp3LixsXeOjeOJuQwaNMh5DR061PxbCpxnxD7YgjF37lzD7bTTTsaKUn8VMX2G5RpO+WZbCHNx\/ve6jwSByFZCAhfZplXFUhFgrx5783if2IvD74gjjjCsqrCYAsPS+EXRTZ482djXhskzHNsn2Kzv1ZXtHmyE5xmrMJhE415OBMJCQAIXlpZSObNKgGE37FJOmTLFXn755XJpx2IxZ30FT7YU+Bej4BcFt2zZMmdijb2LV111leHYJ+jVDX8Oh2XBDRv2sUjjvdNVBMJCQAKXh5ZSFsEjgPFlRI6SMRTJ1e8w2swRQR9++KFhXsz\/Lgr3Z555prMegwmzCy64wHD+erEXbuLEidawYUNnYs3\/TvciEBYCEriwtJTKmXUCLDZhbmn8+PH21ltvlUufLQXelz5bCujRlAsQ4geOPGLodYMNNrCSkhKjrjivSp9++qlddNFF7pFN78xXugd9iEDICEjgQtZgKm72CGyyySZ2yimnuASvu+46d\/V\/MCzHsTzYyKQ343+Xv\/vs5rRo0SJjIzepshVi22235bbMMRyL3U82unMyA5vjy17qRgRCRkACF7IGU3GzS4CN3yw6wbgzw5E4LwcWXni9OOaoPP8wX08++WRD5DhX79RTT61QFYxRv\/jii+68PU5lqBBAHiIQIgISuBA1loqafQKcfIB5Knou9OJw\/lzo7TAP9eqrrxpf\/P53Ybu\/5557jOFYFtdwPFAsFitXBY4h4tSHWCzm5t0aNGhQ7r0ewkeg2EssgSv2vwDV3zhKBwseo0ePNtz8+fPLqDBP5S2VT7aloCxgwG+oE3veKCabtbfYYgtuncPwNA4rLxhTZp\/gwQcf7N7pQwTCTEACF+bWU9mzQqBFixb217\/+1ThAFcfclD\/h8847zzA0\/Oyzz9rrr7\/ufxWKe3qnzKtxKvfhhx9uf\/vb38qVe\/DgwTY47jjiqHnz5nb99deXe68HEQgrAQlcTVpOcSNDgHPOsNKBYyhv4cKFZXVD3BiqxCOMvbhhw4bZ1KlTbbPNNqtwSsCbb77pBA1Ro+6YJ6tbty5VlROB0BOQwIW+CVWBbBBo1aqVYUQYxzAdouBPly0FGCB+6qmnnMV9\/7sg33\/wwQdl5reYd0PkvPJST4Yl6bXiBgwYYHvvvbf3WlcRCD0BCVzom1AVCCkBFVsERCDHBCRwOQas5MNDgPPQcLFYzNjgvGTJkrLCN2rUqMy0VTLLJ2UBA3TjLRzh2B\/MbmFyy188NnPPmTPHWrdu7dyQIUP8r3UvAqEnIIELfROqAtkisPPOOxuOPWIcI4PI+dNGEDBGzOGfWN\/3vwviPRZYODGhWbNmlrhw5oUXXrBbb73VWD3K+W849gMGsR4qUxIC8kqLgAQuLUwKVEwELrnkElddLOhj0cM9xD9YWo+NSs5NY0N03Cuw\/2bNmmUsiPEWjmB70yvs999\/b1hpwfzY4MGDjfPvcN57XUUgKgQkcFFpSdUjawRYaMHhnljSx+iwP2FWW2K3kdWGn3\/+uf9VYO5XrlxpbF5n4Uj\/\/v2ta9eu5crGtofPPvvMdt111zKbk+UC6EEEIkJAApe0IeVZ7AQuvvhih4ChPeaw3EP8gzPRjjzySLdnLnGlZfx1gYCe0gAACpBJREFUIP7RA509e7a1bNnSGKb0F2rs2LE2cuRIYziSa61atfyvdS8CkSIggYtUc6oy2SKAJQ96OF9\/\/bWVlJSUSxYBicViRu\/u22+\/Lfeu0A+cbcfQqje3xtYGr0yLFy82rJTwzL63Nm3acCsnApElIIGLbNOqYjUlMGjQIJcEqyYZ7nMP8Y8dd9zRDjnkEPv5558NMYl7lftXqAcWxvTr18+YI2Qodffddy9XFM6AQ7C7d+9uZ599drl3ehCBKBKQwEWxVVWnrBA44ogjjF4Oc22cn+ZP9NJLL3WPWNxftmyZuy\/0B\/NtH3\/8sVsJisD5yzNq1CgbM2aMMzl27733WixW3tCyP6zuRSAqBCRwUWlJ1SPrBFiByHE6JHzttdcaNh25x3Xo0MHoLXH6gH8YkHeFcNjJxFIJR\/zcf\/\/95p9bW7BggbGwhHLR49xqq624lQskARUqmwQkcNmkqbQiR4BDP5s3b26YvHriiSfK1Y+VlNioRFTKvcjzAz1Iznlj2T9bA3bYYYeyEuB3yimn2HfffWc9e\/Y0THOVvdSNCEScgAQu4g2s6tWMAD0hbDSSCisSEQzug+TovTG31qVLF2OY0l82jsaZOHGicaYdi2L873QvAlEnUGwCF\/X2VP1yQIDeUZMmTeztt982xCIHWdQoyT59+ti0adOspKTEGFb1Eps3b555C2UQusaNG3uvdBWBoiAggSuKZlYla0KAIUhveT1DljVJK1dxO3bsaAyleukzX9ivXz9bvny59e3b13r37u290lUEioaABK5omloVrQkBBC4WixlmrjgvjUUmZ5xxhjuKhg3frFJ8+umnbebMmUbP6YcffqhJdjWOy+IXenVNmzYN1FaGGldMCYhANQhI4KoBS0GLlwCnCRx99NEOAL0ijBjfeeedds011xhnxWEai71x9KSwdsIhqbFYzBo0aOC2GmD669BDD3UmtFjROHjwYBsxYoSNGzfOpk+fblj1x3311VflVmu6DKv5QTpXXnml2wpw9913W\/369auZgoKLQDQISOCi0Y6qRR4IsH9s0qRJdvPNN9sdd9xhzGtdddVVbgn+cccdZwcddJCxubpZs2ZGL48isXrx\/fffNyyMjB8\/3ujpDR8+3Diahl4hKxv32msvY+Ujjh4X2w6Y82vbtq1169bNjjrqKKO3yFE+\/t4iIktv0W8Qms3enTp1Mg4zZWM3ZaIccgUnoAIUgIAErgDQlWU4CWC\/8YADDnArFdkegOiw4dsvOgxRfvrpp8YQJUaP2YP27rvv2pQpU9xG62SiuNtuuxmiiEMYf\/31V1u4cKFhT3Lq1Kn22GOPGb1FVnH6e4sMk9Jb5KQA5gkRRnqO5M3qT8KHk7RKLQLZISCByw5HpSICFQhwdpzXE+vatWtZTyxRFOmJIYo4xImtCJxkgMAxj+YZSEZIBw4c6BaNcHhp586d3UGlm2++uTP+TK8NM12xWMywsFKvXr0KZZKHCBQTgcgIXDE1muoafQLMm2EmLHHuDruYWCrxz90xb8eJB5wBR2\/vlVdeKTOqHH1SqqEIpCYggUvNRm9EIDQEGKLcaaedDPuZDF2GpuAqqAjkkIAELodwlXRYCKicIiACUSQggYtiq6pOIiACIiACJoHTH4EIiIAI1ICAogaXgAQuuG2jkomACIiACNSAgASuBvAUVQREQAREILgEgi9wwWWnkomACIiACASYgAQuwI2joomACIiACGROQAKXOTvFDD4BlVAERKCICUjgirjxVXUREAERiDIBCVyUW1d1EwERyJyAYoaegAQu9E2oCoiACIiACCQjIIFLRkV+IiACIiACoSdQQIELPTtVQAREQAREIMAEJHABbhwVTQREQAREIHMCErjM2SlmAQkoaxEQARGoioAEripCei8CIiACIhBKAhK4UDabCi0CIpA5AcUsFgISuGJpadVTBERABIqMgASuyBpc1RUBERCBYiGQC4ErFnaqpwiIgAiIQIAJSOAC3DgqmgiIgAiIQOYEJHCZs1PMXBBQmiIgAiKQJQISuCyBVDIiIAIiIALBIiCBC1Z7qDQiIAKZE1BMEShHQAJXDoceREAEREAEokJAAheVllQ9REAEREAEyhGolsCVi6kHERABERABEQgwAQlcgBtHRRMBERABEcicgAQuc3aKWS0CCiwCIiAC+SUggcsvb+UmAiIgAiKQJwISuDyBVjYiIAKZE1BMEciEgAQuE2qKIwIiIAIiEHgCErjAN5EKKAIiIAIikAmBUoHLJKbiiIAIiIAIiECACUjgAtw4KpoIiIAIiEDmBCRwmbNTzFIC+hQBERCBQBKQwAWyWVQoERABERCBmhKQwNWUoOKLgAhkTkAxRSCHBCRwOYSrpEVABERABApHQAJXOPbKWQREQAREIHMCVcaUwFWJSAFEQAREQATCSEACF8ZWU5lFQAREQASqJCCBqxJR8QZQzUVABEQgzAQkcGFuPZVdBERABEQgJQEJXEo0eiECIpA5AcUUgcITkMAVvg1UAhEQAREQgRwQkMDlAKqSFAEREAERyJxAtmJK4LJFUumIgAiIgAgEioAELlDNocKIgAiIgAhki4AELlskw5SOyioCIiACRUBAAlcEjawqioAIiEAxEpDAFWOrq84ikDkBxRSB0BCQwIWmqVRQERABERCB6hCQwFWHlsKKgAiIgAhkTiDPMSVweQau7ERABERABPJDQAKXH87KRQREQAREIM8EJHB5Bp7b7JS6CIiACIiAR0AC55HQVQREQAREIFIEJHCRak5VRgQyJ6CYIhA1AhK4qLWo6iMCIiACIuAISOAcBn2IgAiIgAhkTiCYMSVwwWwXlUoEREAERKCGBCRwNQSo6CIgAiIgAsEkIIELZrsklkrPIiACIiAC1SQggasmMAUXAREQAREIBwEJXDjaSaUUgcwJKKYIFCkBCVyRNryqLQIiIAJRJyCBi3oLq34iIAIikDmBUMeUwIW6+VR4ERABERCBVAQkcKnIyF8EREAERCDUBCRwBW4+ZS8CIiACIpAbAhK43HBVqiIgAiIgAgUmIIErcAMoexHInIBiioAIVEZAAlcZHb0TAREQAREILQEJXGibTgUXAREQgcwJFENMCVwxtLLqKAIiIAJFSEACV4SNriqLgAiIQDEQkMDlqpWVrgiIgAiIQEEJSOAKil+Zi4AIiIAI5IqABC5XZJWuCGROQDFFQASyQEAClwWISkIEREAERCB4BCRwwWsTlUgEREAEMiegmGUEJHBlKHQjAiIgAiIQJQISuCi1puoiAiIgAiJQRkACV4Yi3RuFEwEREAERCAMBCVwYWkllFAEREAERqDYBCVy1kSmCCGROQDFFQATyR0AClz\/WykkEREAERCCPBCRweYStrERABEQgcwKKWV0CErjqElN4ERABERCBUBCQwIWimVRIERABERCB6hKQwK0hpjsREAEREIEIEZDARagxVRUREAEREIE1BCRwa1joTgQyJ6CYIiACgSMggQtck6hAIiACIiAC2SAggcsGRaUhAiIgApkTUMwcEZDA5QiskhUBERABESgsAQlcYfkrdxEQAREQgRwRKAqByxE7JSsCIiACIhBgAv8PAAD\/\/\/61ZlkAAAAGSURBVAMAu19++W4s1bgAAAAASUVORK5CYII=","height":380,"width":440}}
%---
%[output:33b82e4c]
%   data: {"dataType":"text","outputData":{"text":"[07:28:19][INFO]  --- S05 | セクション 2: 法科学参照データベースを読み込む  [Stories L2] ---\n","truncated":false}}
%---
%[output:7fef377b]
%   data: {"dataType":"text","outputData":{"text":"[07:28:19][INFO]  法科学参照データベース: data\/list\/forensic_challenge.csv\n","truncated":false}}
%---
%[output:70ed88bf]
%   data: {"dataType":"text","outputData":{"text":"[07:28:19][INFO]    総エントリ数  : 55\n","truncated":false}}
%---
%[output:07a24917]
%   data: {"dataType":"text","outputData":{"text":"[07:28:19][INFO]    処方薬        : 25\n","truncated":false}}
%---
%[output:13d9a5e1]
%   data: {"dataType":"text","outputData":{"text":"[07:28:19][INFO]    日用化学品    : 30\n","truncated":false}}
%---
%[output:85e0ca21]
%   data: {"dataType":"text","outputData":{"text":"[07:28:19][INFO]    カテゴリ数 (8): analgesic | flavor | food_acid | other | solvent | stimulant | sugar | vitamin\n","truncated":false}}
%---
%[output:56444eaf]
%   data: {"dataType":"text","outputData":{"text":"[07:28:19][INFO]  --- S05 | セクション 3: 参照データベースのモルガンフィンガープリントを計算する  [Stories L2] ---\n","truncated":false}}
%---
%[output:09e397d8]
%   data: {"dataType":"text","outputData":{"text":"[07:28:19][INFO]  参照エントリ 55 件の ECFP4 フィンガープリントを計算中...\n","truncated":false}}
%---
%[output:6007f81e]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   2% ( 1\/55) FP\r[----------]   4% ( 2\/55) FP\r[#---------]   5% ( 3\/55) FP\r[#---------]   7% ( 4\/55) FP\r[#---------]   9% ( 5\/55) FP\r[#---------]  11% ( 6\/55) FP\r[#---------]  13% ( 7\/55) FP\r[#---------]  15% ( 8\/55) FP\r[##--------]  16% ( 9\/55) FP\r[##--------]  18% (10\/55) FP\r[##--------]  20% (11\/55) FP\r[##--------]  22% (12\/55) FP\r[##--------]  24% (13\/55) FP\r[###-------]  25% (14\/55) FP\r[###-------]  27% (15\/55) FP\r[###-------]  29% (16\/55) FP\r[###-------]  31% (17\/55) FP\r[###-------]  33% (18\/55) FP\r[###-------]  35% (19\/55) FP\r[####------]  36% (20\/55) FP\r[####------]  38% (21\/55) FP\r[####------]  40% (22\/55) FP\r[####------]  42% (23\/55) FP\r[####------]  44% (24\/55) FP\r[#####-----]  45% (25\/55) FP\r[#####-----]  47% (26\/55) FP\r[#####-----]  49% (27\/55) FP\r[#####-----]  51% (28\/55) FP\r[#####-----]  53% (29\/55) FP\r[#####-----]  55% (30\/55) FP\r[######----]  56% (31\/55) FP\r[######----]  58% (32\/55) FP\r[######----]  60% (33\/55) FP\r[######----]  62% (34\/55) FP\r[######----]  64% (35\/55) FP\r[#######---]  65% (36\/55) FP\r[#######---]  67% (37\/55) FP\r[#######---]  69% (38\/55) FP\r[#######---]  71% (39\/55) FP\r[#######---]  73% (40\/55) FP\r[#######---]  75% (41\/55) FP\r[########--]  76% (42\/55) FP\r[########--]  78% (43\/55) FP\r[########--]  80% (44\/55) FP\r[########--]  82% (45\/55) FP\r[########--]  84% (46\/55) FP\r[#########-]  85% (47\/55) FP\r[#########-]  87% (48\/55) FP\r[#########-]  89% (49\/55) FP\r[#########-]  91% (50\/55) FP\r[#########-]  93% (51\/55) FP\r[#########-]  95% (52\/55) FP\r[##########]  96% (53\/55) FP\r[##########]  98% (54\/55) FP\r[##########] 100% (55\/55) FP\n","truncated":false}}
%---
%[output:7c52c9f5]
%   data: {"dataType":"text","outputData":{"text":"[07:28:30][INFO]  フィンガープリント準備完了: 55 \/ 55 エントリ\n","truncated":false}}
%---
%[output:13f6ebd2]
%   data: {"dataType":"text","outputData":{"text":"[07:28:30][INFO]  --- S05 | セクション 4: 同定検索を実行する  [Stories L2] ---\n","truncated":false}}
%---
%[output:999d46c6]
%   data: {"dataType":"text","outputData":{"text":"[07:28:30][INFO]  同定検索完了: 55 候補を 0.521 秒でランク付け\n","truncated":false}}
%---
%[output:4d77fc0c]
%   data: {"dataType":"text","outputData":{"text":"[07:28:30][INFO]  --- 上位 10 件の同定候補 ---\n","truncated":false}}
%---
%[output:5a6cc48e]
%   data: {"dataType":"text","outputData":{"text":"[07:28:30][INFO]  順位     名前                            カテゴリ             Tanimoto  評価\n","truncated":false}}
%---
%[output:6c9be720]
%   data: {"dataType":"text","outputData":{"text":"[07:28:30][INFO]     1.  IMIPRAMINE                                       1.0000  *** 確定一致 ***\n[07:28:30][INFO]     2.  TRIFLUOPERAZINE                                  0.3273  低類似性\n[07:28:30][INFO]     3.  NORTRIPTYLINE                                    0.2609  低類似性\n[07:28:30][INFO]     4.  CYPROHEPTADINE                                   0.2444  低類似性\n[07:28:30][INFO]     5.  BUSPIRONE                                        0.1695  低類似性\n[07:28:30][INFO]     6.  nicotine                      stimulant          0.1569  低類似性\n[07:28:30][INFO]     7.  salicylic acid                analgesic          0.1463  低類似性\n[07:28:30][INFO]     8.  benzoic acid                  food_acid          0.1316  低類似性\n[07:28:30][INFO]     9.  benzaldehyde                  flavor             0.1316  低類似性\n[07:28:30][INFO]    10.  BENZNIDAZOLE                                     0.1311  低類似性\n","truncated":false}}
%---
%[output:2ed93b10]
%   data: {"dataType":"text","outputData":{"text":"[07:28:30][INFO]  --- S05 | セクション 5: 容疑者ショートリストを作成する  [Stories L2] ---\n","truncated":false}}
%---
%[output:21270678]
%   data: {"dataType":"text","outputData":{"text":"          Name           Tanimoto    Category    IsDrug    MW_Da      LogP     TPSA_A2    HBD\n    _________________    ________    ________    ______    ______    ______    _______    ___\n\n    \"IMIPRAMINE\"               1        \"\"       true      280.42     3.875      6.48      0 \n    \"TRIFLUOPERAZINE\"    0.32727        \"\"       true      407.51    4.9456      9.72      0 \n    \"NORTRIPTYLINE\"      0.26087        \"\"       true      263.38    3.8264     12.03      1 \n    \"CYPROHEPTADINE\"     0.24444        \"\"       true      287.41    4.6979      3.24      0 \n    \"BUSPIRONE\"          0.16949        \"\"       true      385.51    2.0882     69.64      0 \n\n","truncated":false}}
%---
%[output:40289189]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]  物性比較: 未知物質 vs 上位候補\n","truncated":false}}
%---
%[output:958771fa]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    指標              未知物質     上位ヒット        差分\n","truncated":false}}
%---
%[output:9a6bbf37]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    MW (Da)        280.4     280.4       0.0\n","truncated":false}}
%---
%[output:4eef76ed]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    LogP            3.88      3.88      0.00\n","truncated":false}}
%---
%[output:55c8b9fc]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    TPSA (A^2)       6.5       6.5       0.0\n","truncated":false}}
%---
%[output:6edc8818]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]  同定: フィンガープリント確定一致 (T = 1.000000)。\n","truncated":false}}
%---
%[output:9613e6b4]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    MW と LogP の差分はともに ~0 のはず（同一化合物）。\n","truncated":false}}
%---
%[output:26e03d80]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]  --- S05 | セクション 6: 判明  [Stories L2] ---\n","truncated":false}}
%---
%[output:914be905]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]  =================================================\n","truncated":false}}
%---
%[output:1422ca04]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]  法科学同定結果 -- FC-2026-0004\n","truncated":false}}
%---
%[output:19f4a39b]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]  =================================================\n","truncated":false}}
%---
%[output:66767eb2]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    化合物名        : IMIPRAMINE\n","truncated":false}}
%---
%[output:5f6dcae4]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    Tanimoto スコア  : 1.000000\n","truncated":false}}
%---
%[output:37440ca8]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    SMILES（参照 DB）: CN(C)CCCN1c2ccccc2CCc2ccccc21\n","truncated":false}}
%---
%[output:0b8eb9c4]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    処方薬          : true\n","truncated":false}}
%---
%[output:34bae39e]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]  -------------------------------------------------\n","truncated":false}}
%---
%[output:1996b9f0]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]  ステータス: 処方薬・規制薬物が確認された。\n","truncated":false}}
%---
%[output:691997a6]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    有効な処方箋なしでの所持は違法となる場合がある。\n","truncated":false}}
%---
%[output:35f05158]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAbgAAAF8CAYAAAC9s64RAAAQAElEQVR4AeydCdzVU\/7HvxdJiEqUGlS2FmWLUqSyk7LVGEQY+xbTKMbMlGVkG2ms8afU2LK2KEJRIluWMohkSaQSIhH+932efk+\/5z73We59fvfe3+93P16d+1vPOd\/zPo\/7uWf7nnV+138iIAIiIAIiEEMC65j+EwEREAEREIEYEpDAxbBS81YkZSQCIiACISYggQtx5cg0ERABERCB7AlI4LJnp5giIALZE1BMEcg5AQlczhErAxEQAREQgUIQkMAVgrryFAEREAERyJ5ANWNK4KoJSq+JgAiIgAhEi4AELlr1JWtFQAREQASqSUACV01QxfWaSisCIiAC0ScggYt+HaoEIiACIiACaQhI4NJA0S0REIHsCSimCISFgAQuLDUhO0RABERABAIlIIELFKcSE4HcE2jRokVpJpxnEoiY6fvEySaky8dLh2feeeqxsmep7+o6bgSCLY8ELlieSi1DAnyZ+UNl0XmP5xyrCrxHqOg9nqUG3q3OPf87XhyO\/uB\/xzvnOecc0wWeZRrmz59vBOJxJHjn3pF7BK69wHVVwXs326OXPvH951wTUhlwT0EEgiQggQuSptLKmABffETyjnzpcZ0a\/Pe9d\/1Hzv0h9X3\/M879z8mL63T3vWccUwNxvHvE5dw7+p9xPzXwXmpIfSfdNekSL90z716659WJ58UP8ujPl3PS5oiNXuAe5xwJnPMO5woiUBMCEria0IteXFmcJwL5\/JJGDMjPXzTucc2R4J1z9N7lfmXBe4841Q2k573rnXMkcN87cq4gArkmIIHLNWGlnxEBvlRTvwS55n5GCQX4Mnljgz9Jrrnvv1fIc+zxB2zBPkLqOdcEnnkh9Zr73POCP+3Kznmf5xxJg+A\/55rgvcMzBRHIFQEJXK7IKt28EeDLMjXwJeoZkPqM69Tn3jVHnntxa3KsLC3y8Ids8yEN4pIXwTvnyDNC6jnXmQbSnr9mvK8659VNH\/tIr7rv6z0RyISABC4TWno3lAT4gkwNfkP9z7jPNcdCBmzwh2xtIY2K4vKMwHOOBM69gLh45xy59gfu1SR4aZGG\/5xrbOEe5woikCsCErhckVW6WRPwf\/nxJch11omlRCQt0vRue+ccvcAzzjl6wR+PZ1x7zyo78h7vV\/ZOrp6RL4H0ORI4ryhgqz9U9F5173tp8b7\/nGsvcN871zHWBApSOAlcQbAr0zAR4Es2NQRpH2lXJS7VzS+TtHiXQNocCZz7Q1B2+dNMd04+BO8Z59jD0bvnHbnHM+9aRxHIloAELltyihcIAb7MSMg7ck7gC457HLn2B+5z7R05zySQZjZxvXgcU\/Pz0vOOqc9T4\/BeakiNk8m1l1Z14\/A+NhE4r268TN4jXQJxyIfAOfe8c45cc19BBIImIIELmmiB0otqtnzB+YO\/HNxPd819f\/C\/k3rOe6n3uPbue0fu+YN33zt6zyq65r4\/eO\/7jzznmmO6wLPqBOL6RYFrf\/DS4B0C1xwJ3jnvc07gnMDzdIF3sgmk6QUvPulzz7vmyDX3OefINecKIlBTAhK4mhJUfBEoAIGqRIDn6QKmcp9jauB+upD6Xk2uST9dfO++d0z3ju6JQKYEJHCZEtP7IhA7AiqQCMSTgAQunvWqUomACIhA0ROQwBX9n4AAiIAIiED2BMIcUwIX5tqRbSIgAiIgAlkTkMBljU4RRUAEREAEwkxAAhfm2sE2BREQAREQgawISOCywqZIIiACIiACYScggQt7Dck+EciegGKKQFETkMAVdfWr8CIgAiIQXwISuPjWrUomAiIgAtkTiEFMCVwMKlFFEAEREAERKE9AAleeie6IgAiIgAjEgIAErmCVqIxFQAREQARySUACl0u6SlsEREAERKBgBCRwBUOvjEUgewKKKQIiUDUBCVzVjPSGCIiACIhABAlI4CJYaTJZBERABLInUDwxJXDFU9cqqQiIgAgUFQEJXFFVtworAiIgAsVDQAIXfF0rRREQAREQgRAQkMCFoBJkggiIgAiIQPAEJHDBM1WKIpA9AcUUAREIjIAELjCUSkgEREAERCBMBCRwYaoN2SICIiAC2RNQzBQCErgUILoUAREQARGIBwEJXDzqUaUQAREQARFIISCBSwFS2aWeiYAIiIAIRIeABC46dSVLRUAEREAEMiAggcsAll4VgewJKKYIiEC+CUjg8k1c+YmACIiACOSFgAQuL5iViQiIgAhkT0AxsyMggcuOm2KJgAiIgAiEnIAELuQVJPNEQAREQASyIyCBg5uCCIiACIhA7AhI4GJXpSqQCIiACIgABCRwUFAQgewJKKYIiEBICUjgQloxMksEREAERKBmBCRwNeOn2CIgAiKQPQHFzCkBCVxO8SpxERABERCBQhGQwBWKvPIVAREQARHIKYGYC1xO2SlxERABERCBEBOQwIW4cmSaCIiACIhA9gQkcNmzU8yYE1DxREAEok1AAhft+pP1IiACIiACFRCQwFUARrdFQAREIHsCihkGAhK4MNSCbBABERABEQicgAQucKRKUAREQAREIAwEoipwYWAnG0RABERABEJMQAIX4sqRaSIgAiIgAtkTkMBlz04xo0pAdouACBQFAQlcUVSzCikCIiACxUdAAld8da4Si4AIZE9AMSNEQAIXocqSqSIgAiIgAtUnIIGrPiu9KQIiIAIiECECoRO4CLGTqSIgAiIgAiEmIIELceXINBEQAREQgewJSOCyZ6eYoSMgg0RABERgLQEJ3FoWOhMBERABEYgRAQlcjCpTRREBEciegGLGj4AELn51qhKJgAiIgAgkCUjgkhD0TwREQAREIH4E8idw8WMXuRK98MIL9tNPP0XObhksAiIgAtkQkMBlQy1icSZOnGgNGza0fffd1zbZZBO75JJLIlYCmSsCIiACmROQwGXOLDIxli5dauecc4716tXLOMfwX375xYYOHWoHH3yw\/e9\/\/+NWFIJsFAEREIGMCUjgMkYW\/girV6+2ESNGWMuWLe3WW2+1RCLhWm9vv\/22HX\/88a4199RTT1m7du3sjDPOsCVLloS\/ULJQBERABDIkIIHLEFjYX3\/mmWds1113LRWu\/fbbz9544w2bNm2atW3b1saMGWMffPCBnX\/++a4oCOGOO+5oN910k\/3666\/unj5EIFYEVJiiJbBO0ZY8ZgVHtPr06WMHHHCAzZkzx7bffnt76KGHDMFD2PzFrV+\/vhO0d955x3VVLlu2zPr372\/t27c3JqL439W5CIiACESVgAQuqjW3xu7ly5fboEGDXHfj2LFjbeONN7Z\/\/vOfhnj17t17zVvpDy2TXZiTJk2ycePGWYsWLezNN990XZmHH364ERYsWJA+ou6KgAiIQAQIBCBwEShlDE387bff7N577zW6F6+55hpj8kjfvn3tww8\/tMGDB1vt2rXLlJpxuYqWCCBmTDgZNmyY1a1b1yZMmOBC69atDfFcsWJFmbR0IQIiIAJRICCBi0Itpdg4depUN8520kkn2eLFi61r165unA3Ba9SoUcrbZs8995ztvvvuduWVV5Z75t1Yf\/317YILLrD33nvPEEoCgoh4tky29Ej7999\/917XUQREQARCT0ACF\/oqWmsgrTPG2bp3727MiNxqq61s1KhRhuDtvPPOa19cc8b7RxxxhDHRhPcff\/xxoyW35nHaQ5MmTVzLEEGbNWuW7bXXXrZw4UJDTDt27GjcSxsxy5uKJgIiIAK5IiCByxXZANP94YcfjG5HJoswzrbRRhu5cTYmlpx44onlcvLe32mnneyJJ54w7\/3XXnvN1ltvvXLvV3Rjjz32sBdffNGJaOPGje2VV16xTp06GXl+9dVXFUXTfREQAREIBQEJXCiqobwRjLERaEltt912NmTIEFu1apXrPqRlhuBtsMEGZSJ672+77bbu\/Z9\/\/rnS98tEruAikUg4QSNPJq\/UqlXLRo8ebXRb0n2JTRVE1W0RyDEBJS8ClROQwFXOpyBP6Qbs3LmzEega\/PLLL23PPfd0rSkEr3GyNZVqGHFoXfE+rauq3k+NX9U1rUBE1Zud6Z+9iSuwquLruQiIgAjkm4AELt\/EK8nv888\/d60lxr1efvllIzRt2tR1EXLO\/dTo\/jiI3B\/+8IdK30+Nn+m1t75uypQp1qZNG7dovEePHm793bvvvptpcnpfBERABHJGoDKBy1mmSrgsgR9\/\/NGNse2www6u+69OnTo2cOBAF5jVyJhXIpEoE8mLg+DQZejFYbp\/uvfLRA7gYv\/997fZs2cbSws23XRTt6B8l112cTMxv\/vuuwByUBIiIAIiUDMCEria8atRbKbdM2mkVatWbsyMafkszqYlhENkAgu3\/ZmkxmEMzB8n9X1\/3KDPGY9jacFHH33kXH8xBjh8+HBjDFCuv4KmrfREQAQyJSCBy5RYQO+\/+uqrtvfeexvT\/j\/99FO3Tg03WbjX2mabbdLmkhoH11rTp093LrkqipM2oYBvbrbZZs71F\/bts88+znlz\/\/793bjhjBkzAs5NyYmACIhA9QhI4KrHKbC3vvjiC+cImTVlM2fONNad3XHHHW4KPoKXLiPWodHt2KFDB\/PHYcyNiSjp4hTiHk6eEWlcfzVr1swtPu\/SpUupiBfCJuUpAiJQvAQkcHmq+5UrVxrT6plejwd\/1qPh0Z8xttNPP93WWadsVfA+gTh0YTLOxrIAxuYqipOnolSZDa6\/5s6da3SxMvvS64ZlFibdsFUmoBeKnYDKXwkBfkQeddRRbtlQJa\/pUZJA2W\/V5A39C5YAY2YPPvigeX4dv\/\/+e2PWISLFOBW+H1NzHD9+vHs\/NY4nGunipKZR6OsNN9zQTZJh0gtuvxBr1vIxkWbkyJGFNk\/5i0AkCdA7ctBBB9ljjz1m9PxEshB5NFoCl0fYykoEREAERCDHBHzJS+B8MII+pSVWr149O\/bYY23BggXOQfLzzz9v3G\/evHm57F5\/\/XVjzKpnz57ufeLstttuVlmccomE7Abr8licjsNn\/GV+9tlndvLJJ1uDBg0M35ghM1fmiEBoCYwZM8aOOeYYo5v\/rLPOsnPPPTe0tobFMAlcDmviuOOOM9aEMb7G+BOzDBGw1CwXLVrkJp4wiYRZkQ0bNnTry1hjhv\/HdHFS0wj7tbfjwd13323rrruuffPNN3b00Uc7R85ht132iUChCdx8883O4TnbYjEOf+utt5Ybty+0jWHMXwKXw1phMTbJMyiMH0e+2Ln2Ar4iGYfzJp4ghEw8YV0Z68sIqXG8uIU7Zp8z5aP1Nm\/ePEskEsa6ua+\/\/jr7BBVTBIqAABPNzjvvPGM8\/\/rrr3eTt4qg2IEUUQIXCMb0ibDHGk\/Y1oajP9BNyezI\/v37u1YeE0+YkIHgbbLJJv5XY3dO96y3ISszQ2NXQBVIBAIggKBdeOGFNmjQINfrcdddd9lf\/vKXAFIuniQkcDmsa6bIk7x35JzAFjSMs82fP9\/atWtnojbo\/wAAEABJREFUzz77rBuXwwMIz4shMDZJOb0j5wrxJ6ASVo8AvTt\/+tOfjGEKfgziAOKUU06pXmS9VUpAAleKIvgTfoGRaiJR1o8ki7NZuH3bbbe5xdDdu3fntVgGWqZ4XGFHBH8BK2Ljf0fnIlCMBBja6NWrl7G8CNd7EyZMMNa9FSOLmpZZAldTglnGHzVqlJ155pmu6yHLJCIR7e233zZmhzI4HgmDZaQIFJAAk68OPPBAmzx5sjVq1MgYv8exeQFNClHWmZsigcucWbVjqJVibmAcYIlE2Vas2EBFQQTWEqCXo1u3bm7fR3zLIm64v1v7hs4yJSCBy5SY3hcBERCBgAl8+OGHxobFb731lttnkXF6vP4EnE3RJSeBy2GVR6yVkhMSFTGo6H5OjFCiIhBiAnPnmvXps7WtWtXI9thjD5s2bZo1bdo0xBZHxzQJXHTqSpaKgAjEjMD06WZ77202e\/b61q3bZJs6darh6CFmxSxYcSRwOUSvVorG4HL45xWupGVNRgQmTjQjHHyw2fLlZkccYXbXXZta6pKijBLVy+UISODKIdGNIAlI5IOkWZxp\/fDDD7Eq+H33mR15ZEn48Uezk04yGzvWbIMNYlXMUBRGApfDatCXe8VwxaZiNnqylsBll13mHHNvttlmzqMHO8R7fztr34rO2S23mPXta\/bLLyVh4ECze+4xW2+96JQhB5bmLMl1cpayEq5winwxofG+jBKJsssEiomBypodAfy3XnXVVYZXj2XLlhk+GffZZx\/D4w8urJiM8euvv2aXeAFiXXONGRsA\/P672bXXloShQ830v4bl7D8JXM7QKuHKCEj4KqOjZ3jPv\/LKKx2Ivfbay5555hnDETmzCz\/++GPDhRVrxrbYYgvr06ePsSUTmwm7CCH7QNAuusiSLVCzddc1u\/NOs7\/+tSSEzNTYmSOBy2GVhuVLPIdFrDJpMagSkV5IIUBLzfOef91119nMmTNtv\/32MxyRf\/755zZnzhyjdbf77rsbLbuxyQGsk5IDWYjdAQcc4N5jC6qUZAtyuXq1GS4kb7zRrHZtswcfNDv11IKYUpSZSuCKstoLX2gJX+HrIGwWsH0SG3n6vecPGDCgnJlt2rSxwYMH22uvvWY4LKc1hzur1Uk1oaXXv39\/Y6NdfKDyHrt0lEskDzeYQNKrl9nIkWYbb2w2frzZ0UfnIWNlUUpAAleKIvgTfYlXvEwgeNpKMTcE8pMq42zHHXec3X777cmWTm2rrvd8tl664IILbMqUKUbrbsSIEYaDb7aqwgfqkCFDrG3bttap0zK79FKzV17hbzL3ZVq+3Oygg8yefNKsQQNLdrGaJRuXuc9YOZQhIIErg0MX+SIg8c8X6XDnwxIAgt97\/sSJE7Pyno9z4tNOOy3ZUhpvS5YssYcfftj69u1rHTv2sJdeamBXX23WoYNZo0ZmJ55Y0qKiVbVqVbCMFi8223dfsxkzzLbe2pJdrCX5BpuLUqsOAQlcdShl+Y6+xPm1\/Lujl0gk3FEfIuAR8Dznp3rPZ7zNeyfbIwumj072BzL55PnnHzc8hjAlf4cdzNhEfvRos549SwItrMMPN7v3XrPlyyvPEZHcdluzm28u\/x5LAHi24YZm9eqZtWxZInI77lj+3WK5U+hySuAKXQNFmr\/Ev0grfk2x8ZzftWvXZOtmpgu59J7PzEXcYTEl\/\/33zebMMeO8c2czwsqVZhMmmFtw3bChOddZN91k9tlna4z1HZYts+S4nxliuWCB70Hy9JtvSp7VqWM2bpw5Ud1qq+QD\/SsYAQlcDtHrS1wtuBz+eUU2aab5s56NvQJbtWplBBZw58t7fps2JQJFFyJhwQKzO+6w5NiduWn8L75o1r9\/Sfci7w4ebPb66\/wtlyCvX9+sSRMzpv6X3Cn\/uemmZohl+Se6k08CErh80g46rwinJ\/GPcOXVwHSm+O+dbE6xPQye89nzjMCsxxokW6OojJOdfrolx+7MFi0yo\/vymGNKZj6++67ZkCFm7dubTZpUkg1eR2gBPvZYSZySu\/oMIwEJXA5rRV\/i\/OrVGFwO\/8QilfSsWbNs3333tS+++MK6d+9uzz77bLKV09CFsBSE8bgTTijxDclYHV2Xp51m1ry5Wdeua61MDu9Zt25m551nFjNXmWsLGYMzCVwMKjGKRZD4F7zW8moAMyPxPMLC7COOOMK4rlu3bl5tyDQznB8fdpjZiBElY2tMHvGnwUSTpFbb5Zf77+o8TAQkcDmsDX2JqwWXwz+vyCR933332ZFHHmkrV660fv36GZ5HNkA9IlOC9Ia2bm3Wv78ZXkr+97\/07+huYQlI4ArLv2hzl\/gXR9Xfcsstbi3aL7\/8YgMHDrS7777b1mMQKybF\/8c\/zBo3rnzCSUyKWrYYEbmSwOWwovQlrhZcdf+8Lr74YiNst912htupSd6MhuomEML38Cl57rnnul01rr32Whs6dKglEokQWpq9SbjgogU3ebLZ009nn45i5oaABC43XJWqCIiACIhAgQlI4ApcAemzj\/9dtW7X1vGNySbA9ddfb4SPPvrIzS489NBDzfOziANhuvjWxgj3GXV70UUX2aBBg2zddde1O++80\/7K\/jDhNjtr65hRmawut7A760QUMScEJHA5wVqSKP+jc5ZIxKtbhjJVN4hB5aToxkMMvLdwU9WyZUtj65cFCxbY8OHDjS1gmjRpYieffLI9\/vjj9iNu6r0IITvi0f+UU04xRLt27dr24IMP2qlFsD8Mnk9iMG8mZH9NNTdHAldzhhWmoC\/3CtG4cRmeJhLFKf7sRH3mmWea18q56667jEBrje1d2M+M7WDY96x169bOefDIkSPdbMTNNtvMiR77o+HyCo7+UKhzhLdnz56GnRsnB6fGjx9v+IMslD25yJeW2t\/\/Xj7l5NCpPfBAiQuwdfStWh5Qge6oKgoEvliylciXr2m2hjn++OPtjjvuKLM1DC0f7+11kt+SbOg5ePBgmzt3rtF1yb5nnTt3NuIjhOx71rRpU\/P2PXvvvfe86Hk\/Ll++3A466CBjckyDBg0M+2h55t2QHGfoLe72Z\/Ptt2ZPPWWGW6+BA82K9DebhfE\/CVwOa0Vf7hXDLVY2\/q1hNt10U7eP2VFHHVUxqDVPWrRoYex7hs\/Gr776ykaNGmW9e\/e2OnXqmLfvGT4dt91229L3PMZrksjZgVZkt+Q3P7ZtvfXWznlyB\/alyVmO4UqYhd4HH2z23\/+Gy67srIlXLAlcvOozdKXxvmQTiUTobMu3Qd72MJMnTzb2Lps6darhdDhTOxo2bGgnnnii2xR08eLFNm7cODv99NPduN38+fPduB3pNm7c2L1HVyGtvkzzqc77jBN26dLF3nzzTWuZHDtE5HYssv1h9tqrhNRLL5Uc9RkeAhK4HNaFvtwrhltsbGjldO3a1bVugtwaZsMNN7TDDz\/cdXfi43H69OluQfX2229viN\/o0aONcTG6DXmP\/dG+\/TbZp1Zx1VT7CV2nOE6eN2+e6ybFafJWRbg\/TKdOJcgQuF9\/LTnXZzgISODyWw9Fl1uxCVm6Ck7dHoZWTi62hmFKPoLDguoPPvjA8NzPOeN2TACZMGGCnXTSScYkFd5jksrnn3+ezuQq773yyivOcfLChQsN4cZx8uabb15lvDi+0KSJWbNmZt99Z8buA3EsY1TLJIHLYc1V9uU+YMAA4xdvDrMPddKVsQm14Rkah8ggJv7tYfK1NUybNm1caw5BRWSZ1NKjRw9jAsuLL75o\/fv3N1pcvEdgQgvjeVUVETFjOcPSpUutV69ebmLJJptsUlW0WD\/3WnEzZ8a6mJErnASuAFX29NNP2w033GD88j322GPt008\/LYAV+cmSTS2ZAbjRRhvlJ8MQ5VLR9jBZm1iDiHSLMk7HeBzdpQ899JDzEYlH\/3eTzQ7CkCFDXFejN6GFmZCsa\/Nni+PkQw45xFasWOHG9x5++GHbQAvATONw\/r+S8JxL4HJYF14rJTULhG3YsGHGWiEWwjI4z3oovjRS3436dbNmzYwvTFoN\/rJ4bBKJhP92bM6ffPIXO+aYs4ztYfr06eNaOYhJGArIeBwzMBmPY5xuypQpbjbn+eefb1tuuaXR2vMWmDdu3NitvePvk9meJ5xwguFVhXdHjhwZK8fJNakbT+DUgqsJxeDjSuCCZ1ouxdRfweuvv76bys26pb59+9pPP\/1keLRA6PjS8b78yyUUwxu\/\/fZb7Eo1ZozZEUfUsrp1Z9h55w00Wj3UeRgLSusL584ExuQ+++wzY6IKXeg4fqYbEu8p\/H0+9thjboE+HlV4N5GI54+TbOpp550t+YPV7MMPzRYvziaFnMcpygwkcHmo9nr16hlTw1Ozwv0SgkZX1l7Jn4AM2DMJoGPHjsY9QmqcqF8zqYEp7kyIYA0XX6K0Dj755JOoF83Zf8stZiedZMlWjlnPnhvaTTcNdf4Y3cMIfFAvjBled911Nm\/ePDdRhZYbXcy0whE3tryJQFHyaiI7AO2xB7tnmDGbMq+ZK7MKCUjgKkRT8wf\/+te\/XBcOM9hwnnvccccZX\/CpKe+R\/D+DQf9Ro0YZXULMUOuUHLUmIAYs7E2NE7VrFjhfdtllxuxBpq5jPwudEXVaBwgdExaY6UfAlRXvRClcc43ZueeWfMlde22J26aoN3KYfPLII4+4MTe8lUjcKv6LTP4v6x5K4ByGUHxI4AKqhnTJXHLJJcaA\/t\/+9jfjF\/D9999vLIKlxZI63pZIJNygPbPt8D9Yq1YtIyAGdF0iAqtWrUqXTajv0d06duxYw5\/iVVdd5bpjGf\/B3yLixvgP3bSUlQXLrNUiMLsPTowHhbqASeN+\/93soovMBg2yZGvN7M47zeLoPD8sY4hJ5KH8l+yEcXZJ4ByGUHxI4HJcDaw5uvLKK80bb1u5cqUbb8OtEt2TCIDfBISQ6drvvPOOERADfjnzZd+uXTubOHGi\/\/VQn7\/66qtGdxeTLJgpis9ElkYwg49ZfXR5MfYDB8SOaext27Y1As6GEXVadvg0RCSZ3BC2Aq9ebXbKKWY33mhWu7bZgw+aFYHz\/LBVQyjsoQW3TvIbNflnbz\/\/HAqTit6IZHUUPYO8AMApLl\/kL7\/8sjHGRlcl42348HvrrbfK2YAnCgJiQCuHriIW77KOiS98pnWXixSSG4jVGWec4co5c+ZMY6wR8WJMEcFLZ2b9+vWduymWFRDwpM+09g022MA57kUkadXhjxEPGunSyPc9dq3p2dNs5MiSCQbjx5uxN1jmdihGHAgk\/4STPTRmyd+w9uabcShR9MsggctzHe65557mjbfhj\/D555+33XbbzXVPMmU7nTm0cmbPnm3Dhg0zxq1Yn7TLLru4mZhBuV1Kl2+m9\/yt0xEjRrjxR6aT03pFrGixVTdNPOkjivwQYMbeTjvtZIxFMn2dFl737t2NLt9Vq5JNqOomGuB7y5ebHXSQ2aRJZg0aWLEYs0gAABAASURBVFKEzQ44IMAMlFQkCdCKw\/Dk7zoOCgUmIIErQAXwRc\/kEf94G2NtjM\/RLZfOMS5jVLReWDSNaDC9ni97vMcjAIWelMECYsbZ6Er9\/vvvjZYmwoZtNRm7oWVHeemu9Vp1dOPiqHjAgIHWtGnCko1FS9MIzlnNfvmlWbduZjNmmG29tRlfZkXkPD9nXOOQcCHG4eLALVdlkMDlimw10mWhN+NtdMkhCP6xtieffNIIqckwpodoML6Fx3jWKfXv399oGeKSKfX9XF+\/8cYbhjd5HPouWLDAdt11V6NViuA1b9480Oy9Vh1doLfddltSZIbY0qXrWrKxaMkGbXK8z2zUKDO6DgPN2JdYsojJ8pq9+aZZy5YlIldkzvN9NHSaSqBTp9+T3ZRv2k8\/3Z36SNcFICCBKwD01CyZOo8gMNZGK+j999+3ww47zAVmFNJqS42DkDBhg5mHzZo1M09oGKvKx5oyJoEwzoawsjAY4aULFeFF8FLtDfIav4dnnnmmjRlzss2da8Ymk3QTvviiWb9+Zltuaa5Vl9TeILN1ee29t9m8eWbt25u98IJZETrPD5Rp3BLjR8\/XX+9n48adGmsXfFGpNwlcVTWVx+eMtbGvFkLBWBuBNWHMuKR78jvclafYgwAy6QKv8XTdMdsQkaRliIeUlNdrfEn3KS3Ilsn\/kxlno7uVLkREGBtZKFzjTDJIoHXrkvVmCxeaPfSQ2f77myV7SF2rbvfdzQnRTTeZLVuWPtElS8y9y1haujdATgsRUUs2lI189tvPbOpUsyJ1np8Ok+6tIZBIJNzkKi6ZYMVRoXAEJHCFY582Z\/9YG6KBeHjjbZ6ocO2PzJ5gA5PNGNaWsaaMyR5Dhgxxi6qZuel\/tybntDIRW7pEEVu6VckTwUOMa5J2TeNusIFZ795mU6aY27IkicMJ0OuvmyFMTZua9elTMhnEn9dnn5lr7TEb8u23zQj+5wggY3ysbbrvvpL1bqzU2Hhj\/1s6F4G1BPBKxNVL\/NFwolAwAhK4gqGvPGO6\/AiIB55NmF7v7xZM9+uQbVgQNCZg7LzzzoZfQZYiMOOQcb7Kc6z4KSJ28MEHG+Ns7BiN0DI+iOAxyaXimIV5kmxc2tChliy\/lbbqWCM\/dqy5mY6tWpnhdQTx8iysU6fEC4nnicS77z\/SYrvhhpL1bv77lZzrURESwAMRxZbAQaGwQQJXWP7Vyp1lBIy3sSaOBdLs2YXgMd7GAurURPbdd1\/jHSZiNGzYMNmdNtWYoIED3dR3K7tmAgvdjkzLf+qppwwv9HSfMqORLVMqixuGZyy89lp1yWFNu\/his0aNzN57zwyvI3\/+81or\/\/KXkgkjzIwcOXLtfZ2JQKYEOnTo4JbIMNyAm75M4+v94AhI4IJjmdOUEolEsguud7L77V3DlVft5Ld3ZeNtjIUxEQOHuXRfMlbGoumqjMRbCK1GAq0zliIQl3VsTH5B8NbDs2xVCYXs+fbbl7Ta6JJ8+OGSNWx+jyNM7\/7Tn8wIuNn6+uuQFUDmRIYAY+F4HeL\/JSZdZW24ItaYgASuxgjzmwDjbUwgwasJ4204MWa8jYXQCF6qNfXq1Ut21w01FooPotmS+oLvmgXkzM5kjI3AInImvhCXRde0Bn2vR\/K0Vi1z3kYmTzY7\/PCyRcBBMoHuTMbwyj7VlQhUn4DXTZluKKH6qejNmhKQwNWUYIHi47bKG2\/j1yITUuiy3G+\/\/ZwPy1SzmFnJurvU+1zTMmNZAi7AmJHJsgUCY2wsXcBNGO\/FPTARhfDPf5qNHFnSZRn3Mqt8uSGgiSa54ZppqkUscJmiCuf7Xbt2da0zttrZfPPN7bnnnnOuv1ijtsQ\/iyKN+d98801yLGqQIZBMGsFrCMsNGGMjMEsyTbTY32LWZbt2ZuedZ\/brr7EvrgqYAwKewNGCS3WonoPslGQFBCRwFYCJ0m3GyHD9RUuMZQXYzho1XH8xlpbqxmv16tXmPcc1GNd0d+Jai\/G69ddf3wikU4yBIcbhw825\/8IzSjEyUJlrRgAvPjhYZ6IW4+A1S02xsyUggcuWnOIVNQEVXgREIPwEJHDhr6NqW0gXIy22OXPmGNP4ly1bZkwW8ab5k9Czzz5b2oX59ddfG2vkmETCeN4WW2zBKwpJAl26mPXta26ft+Sl\/olAxgTYFotIdFNyVMg\/AQlc\/pnnPEe6JhlTe+SRR4yuEm+hdosWLYxZkYyvsdfcE088YQgeY3Cm\/8oRuO46LeouB0U3qk3AG4crv+C72knoxRoSkMDVEGCYox911FHGuNqwYcPMWwNXp04dt44OkcMzSZjtz4dttWubJXXfNtywfG40aPF4wvO6dcs\/1x0RqIyAlgpURic\/zyRw+eFcsFyYLMLibDyffPzxx3bLLbcY6+hYKF4wo0KUMc6aP\/rI3FY76cw67TSzDz4wO\/LIdE91TwQqJoAHIn5YsvSGGcsVv6knuSIQR4HLFatIp\/vJJ584+9nexp3oo0oCt95q1qyZ2QMPVPmqXhCBcgT4EYnIsUxg1qxZ5Z7rRu4JSOByz7jgObDFDa033HfhfqvgBkXEgNWrzfhdMG5cRAyWmaEjwFrSI5PNf\/YwDJ1xRWCQBK4IKhkvJ6x1a9asWelYXBEUO7si+mL16lVy8eSTZrjvKrnSpwhUn8All1xijz76qHnjcdWPqTeDICCBC4JiyNNgATgmMruSo0L1CGyzjRkeTVasMHv++erF0VsiIALhISCBC09d5MwSCVz2aNkIldjqpoSCQhUE9DhkBCRwIauQXJgjgcueqidwjz9u9vvv2aejmCIgAvknIIHLP\/O85yiByx55+\/Zmf\/iD2cKFZm++mX06iikCIpB\/ApESuPzjiUeOErjs6zGRMOvRoyT+E0+UHPUpAiIQDQISuGjUU9ZW4o8Sj+Z169a1xo0bZ51OMUf0NkYdP76YKajsIhA9AhK46NVZRhbjh5IILVu2tEQiwWmRhuyLvd9+ZsnfB\/bGG2YLFmSfjmKKgAjkl4AELr+8856buidrjhx\/lQceWJLOxIklR32KgAiEn4AELvx1VCMLJXA1wlca2ZtNqeUCpUiK6kSFjSYBCVw0663aVkvgqo2q0heZaLLeemZTp5otX17pq3ooAiIQEgISuJBURK7MkMAFQ7ZBA7NOncx++cXs6aeDSVOpiIAI5JZAOAQut2Us2tTxPzl\/\/nxbZ511bLvttitaDkEVXN2UQZFUOiKQHwISuPxwLkgu7CDATgJbbbWVbZhuR8+CWBXdTBG4Bg1+syVL\/mf8eIhuSWS5CBQHAQlcjOu5SLon81aD229v1qTJrvbUU61t+vTpectXGYmACGRHQAKXHbdIxPIEjjVwkTA4Akb26HGos3KcplM6DvoQgTATkMCFuXZqaJsncNomp4YgfdEPX+PW5PHHH\/fd1WlkCcjwWBOQwMW4et977z1XOgmcwxDIR8eOHZ3LswULFticOXMCSVOJiIAI5IaABC43XEORqlpwwVcDM1IPO+wwl\/AT8r7sOOhDBMJKIMcCF9Zix9+u5cuX2+LFi22jjTaypk2bxr\/AeSyh1005Xt6X80hdWYlA5gQkcJkzi0QMr\/W2ww47yMlywDV24IEHumUXr7zyii1ko7iA01dyIiACwRCQwAXDMXSpeAIX5fG30EFdY1CdOnVs\/\/33t99\/\/90myvvyGio6iED4CEjgwlcngVgkgQsEY4WJqJuyQjR6IAKhISCBC01VBGuIBC5Ynqmp9ezZ07lAmzJlin3\/\/fepj3VdcAIyQATMJHD6KxABERABEYglAQlcLKvVTC243FbsFltsYR06dLBVq1bZM888k9vMlLoIiEBWBLIVuKwyU6T8EPjtt9\/sww8\/dLMnmUWZn1yLLxeNwxVfnavE0SIggYtWfVXL2gULFthPP\/3k1r9tvPHG1YqjlzIn0KtXLxcJv5S\/\/vqrO9eHCIhAeAhI4MJTF4FZEvruycBKWtiEWrdubdtvv70tXbrUXnrppcIao9xFQATKEZDAlUMS\/RsSuPzV4SGHHOIyO\/\/88+3vf\/+7DRs2zEaPHm2TJk0yFoKzJ59mWTpE+hCBvBOQwOUdee4zlMDlnrGXA623zTff3GbPnm1XXnmlXXjhhXbiiSfaoYce6iahtGjRwjbZZBM3HtqgQQNr06aN7b333sb4He9dcMEFNnjwYBsxYoQLuP+aMWOGzZ0717744gtjPNXLS0dHQB8iUG0CErhqo4rOixK4\/NQVQnT\/\/ffbN998YxdffLFdfvnlhmCdcMIJdvDBB9see+xh22yzjXnjoLz37rvv2osvvmgTJkxwLb3hw4fbkCFD7IwzznCB9XX77LOP7bTTTm4MFa8p+BJt166ddevWzXr37m1nn322ay3edNNNNmbMmNLW4oLk2Ktai\/mpe+USDQISuGjUU0ZWSuAywpXVyytWrLB+\/fq5FtY\/\/vEPu+aaa5zopHZReqLDpB\/8Vr711lv23HPP2YMPPmi33HJLqSgef\/zxRkAY27dvXyqMP\/\/8s2vJvfPOOzZt2jR7+OGH7bbbbnOtxf79+1vfvn1LW4vNmzd3rcXatWs7cUQUEcqtttrKCe68efOyKqsiiUBUCZQTuKgWRHaXEOAX\/KJFi2yDDTYwvthK7uozaAKMuX300Ue222672aBBg6pMHtFp0qSJITq0xPr06VPaEkMUaYkRGLt79dVXzRNG\/F0uW7bM7T03ffp0Y8bmqFGjjDgDBw50AtejRw\/r3LmzMellyy23tF9++aVUFOnq\/Pzzz+2pp54yb7ywSmP1ggjEhIAELiYV6RWDL0e+FJndt+6663q3dQyQAONk99xzj\/sRce+991qtWrUCTL18UvXr1087djd06FAjf+yhuxQxY9xu5cqVhqjRWkQMTzrpJJcogszEF3ehDxEoAgISuJhV8iOPPOJKtHz5cnfM70f8c1uyZImdfvrprqAIDJNG3MWaD54zi\/LJJ5+0WbNmGaLy3XffrXmanwOtRW\/cjoksI0eOdBNbyP3uu+\/moCACRUFAAhezauYXPEXSwmMoBB+Y4PHll186wTjvvPPKZfD222+7WZSHHXaYdezY0bbbbjvbdNNNCz6LkhYnLXrEjrHAcobrhgjEkIAELmaVesQRR7gSIXTM6HMX+giEwH\/\/+18bO3asmxU5MtkqWmed8v\/70J3ILErGu\/bcc09j4kfdunVd\/tnMomQslbG7tm3bWteuXe3oo4+2s846yy677DI3DudvLc6fP98qai0itMTFd+a\/\/\/1vZ0\/YPmSPCARNoPz\/oUHnoPTySoDxFgKZ3nzzzW62HucKNSPADwYmlpAKU\/u33XZbTsuFXXfd1U3\/97ooPdFBWGg50cKbOnWqE8pbb73VrrjiitKlBemEkQkjTBqaM2eOPf\/88\/boo4\/a7bffbldddVXpmjuvtYhNtBbXX399O+ecc8rZdumll7qW5B133GFff\/11uefg6mI7AAAQAElEQVS6IQJxIyCBi1uNJstD64IvQBYJM42cmXnJ2\/qXJQEm7fz5z382ZjOyQPvkk0\/OOCVEx98SO+aYY8q1xNK1xsibfBG46s6ipHuall+qkTvvvLNbUvDDDz8YIp36XNciEF0C6S2XwKXnEvm7\/FofMGCAmzLOlymz7CJfqAIVgBYTPxIaNmzovI3k2wy6PZnMkuoBhUkuFc2ixKtKOjvp2uT+f\/7zH9NEJEgoxJmABC7GtXvttdfaqaeeaj\/++KOxVopp4zEubk6Khi9J1puROAuzGzduzGmoA61FPKCkM5KJL12TY3nffvut6+pM947uiUBcCEjg4lKTacqRSCSM8RZacHyh4R+RL+w0r1Z1qyif08Xbr18\/Y\/E8XkZYnB0HELTuKceNN97ofvxwriACcSQggYtjrfrKxNRwZv8deOCBzrvFAQccYExz972i0woIXHfddfbCCy8YY2dxGrPib2CvvfayxYsX21133VVB6XVbBKJPQAIX\/TqssgR0WeHDcPfdd3cLjxE7pqxXGbGIX8Ap8uDBg92sQ0SAnQDihAPn0JQHEcffJYHrnAQlKgIFIiCBKxD4fGfLWqzJkydbq1atDMe9TC1nNl2+7YhCfkzNZ6kFDpLPPPPMWPpw7NWrl7G2DpdezN4kRKFuZKMIZEJAApcJrYi\/yyzAp59+2tjChR2ojz32WDfLMuLFCtx8Wm6vvfaaW6TNLgGBZxCCBBOJRKmT6KuvvtoIq1evDoFlMkEEyhCo0YUErkb4ohf5D3\/4g02ZMsUaNWrk9iRjTReTKaJXkuAtfv31141Atx1eSlhPSMs3+JzCkeIf\/\/hHwyk3\/jIJdGOHwzJZIQLBEJDABcMxUqnwpYYHer68mYCSzqdipAoUgLEspWCmJIEuyr\/+9a\/WpUuXAFIObxJMQKKcnoV4VdGPHY+GjnEgIIGLQy1mUQZ2m37iiScMjxeey6gskolNFNa6vf\/++0ZgXzW6KWNTuEoKwjKIrbfe2ghMrJk4cWIlb+uRCESLgAQuWvUVqLXdunWzBx54wNZbbz37xz\/+4Zz3BppBRBJ77rnnjEXc7OtGGDVqlNvrLSLm18hMynvhhRc6v5YkVJEHFJ4piEDUCEjgolZjAdvLbLr\/+7\/\/c9PhL7roIuPLPeAsQp0cC+AZh8TnI602Qvv27UNtc9DGsb8dYYsttjA2REXwq5eH3hKBcBOQwIW7fvJiHZtiDhs2zPiSP+200wxP+IS8ZF7gTNhS6NNPPzXWCDIeRSiwSXnPfsMNNzSCt1sCjrrzboQyFIEcEJDA5QBqFJPky43Fv0ywwLUXAe\/1USxLdW0eN26ca7Hy5c5kG7rrCNWNH7f3mGxUr149owU3c+bMuBVP5QkZgXyYI4HLB+WI5IF3elpwK1euNAJbw8yePTsi1mdm5pIlS4xuOWKx1m3HHXfktKjDJptsYmeffbZjwN+CO9GHCESYgAQuwpUn00VABERABComIIGrmE20n2RhfSKRsNtuu8169+7tAhMwDj74YPvggw+ySC3cUc466yz76quvrHv37nbOOeeE29g8WsdEo4033tg5AXjjjTfymLOyEoHgCUjggmca6RRZ\/DtmzBgjHHTQQc7j\/CGHHGKLFi2KdLn8xrNJKF47Nt10U7vnnnvcDFL\/82I+32yzzdwegkw4wqNLMbNQ2aNPQAIX\/ToMvATsPkB49NFHrVOnTjZ\/\/nxjB4Jly5YFnle+E1y4cKH179\/fZXvTTTe5Bc7uQh+lBAYMGGDU\/9ixY2PZei8tqE5iT0ACF\/sqzr6AzC5kpiGePebMmWOHHnqoRXkHAlolf\/7zn42tgnr27GnsGJA9nfjGxF8pS0d+\/fVXu\/baa+NbUJUs9gQkcLGv4poVkC4rdiBo1qyZzZo1y4444ghbtWpVzRItUGy8lbBlELsqjBgxokBWRCPbSy65xHm4oTv3k08+iYbRsjIcBEJkhQQuRJURVlOaNm1augPBM888Y3j+iJpTXrpZ+dKGMRNp2E2Bc4X0BFq0aGF9+vRx2yndcMMN6V\/SXREIOQEJXMgrKCzmbbfddkZLjoXA999\/v5177rlhMa1KOxDjfv362YoVK4yuNxaxVxlJL9jf\/vY3Y9ugO++8M1aTjFS1xUNAAhe5ui6cwe3atbPHHnvMOSKmFfTPf\/6zcMasyZmlDLTOXn31VaP78b777rP\/\/Oc\/NmTIEMM7ywknnGC77bab4ZWFligTS9ZE1aEKAoy9stj\/p59+suHDh1fxth6LQPgISODCVyehtqhr16720EMPufGZyy+\/3P7973\/X2F68pnzxxRc2d+5cmzFjhgvsV8f4D4KEA2R8RtL6OuCAA6xNmzbWpEkTq127ttGi3HbbbW3PPfc0ljOwnxvCRhyEDhdcb731luGlg2UPvO83mLwZm1uwYIH\/ts7XEKAVxylbKjE5h3MFEYgKAQlcVGoqRHbyq571Y3Rf\/eUvf3HrpjAPP5Zffvmlsa8YQsV+c7x3\/fXX26WXXupcYx199NHGNj20BpmtV6dOHefol9bVTjvtZPvss48L3ixHpvTTGqMFMXr0aGMMkPRZl\/fzzz874WrevLmxvx0Cdtxxx7nuU7b\/QRyJg\/Pg7777zrCHbkps9QL2091aLGu+vHJX9wjX\/fff3+DHD4HqxtN7IhAGAhK4MNRCBG2g669v377O8rvvvtuN1bB2asstt3QtLISKGZennHKK4aH\/6quvNsZyWFs3bdo0e+edd4w1aXR\/IXKIHaKH+BEQwjPOOMMJIwJJHggUXY0IHEKKoHpdlGzzQhclLTZabogiLTnsRFxZz7d06VJjayBn9JoPHAwj1NynFUlY80iHNQTgxyk7TqT+QOC+ggiElYAELqw1EwG7Ro4c6VpjmMoaM47sEI7Isf1Mjx49DBFEaBiv4wuS\/eZYW4dQsbaOxeM\/\/vijffbZZ0ZXIp7sCXgauf32243WF60sZm7Sqtt7772tVatWxixINmolz+oEduzmPcSSlh\/nBNJCiFn6gH0E7iusJcAPjs6dOxs\/ELS8Yi2X4juLXoklcNGrs1BZ\/OyzzxpC9fnnnxsix5gWraDXXnvNKhpHo4sToWIsrX79+nkpD3m2bdvWsJOxPX+ml112mXPXxTgTgZ0G\/M91buYtsWBMjlazmIhAFAhI4KJQSyG2MZFIuC5JxtBCbKYTMO9Lmu7S1atXl5q76667OldkeGkhFPNYE9sj3XHHHe7HSimg5AkTeOhKpkuZMcvkLf0TgdATkMCFp4pkSY4JsHB5hx12cL418bPoz84bZ+IeE1q+\/\/57Tosq0E3LTNUzzzzT6B72F55xSpxTc4\/uZI4KIhB2AhK4sNeQ7AuMADslMOGFBK+88kpjATjnhC5durjZm0yOYVww9Qued+Ie\/v73v7vuZjZ\/7devX5niPvDAA8bEHm5eeOGFHBREIPQEJHChryIZGCQBHCxvs802bikDY4T+tGnFEbiHeyrGEzmPRKiBkTNnzjQCaxqZuMNEILojvSQZk\/REjZmtvXr18h7pKAKhJiCBC3X1yLigCdSqVcu8L+t\/\/etfZZJnc1dC+\/bt3WaorOEr80IMLxhzpLVGYPcAxik7dOhQpqRsCEvrjYlBTMIp81AXIhBiAhK4EFeOTMsNAVohjRs3NtbOsXA8NZdBgwa5W0OHDjX\/kgJ3M2YfLMGYN2+eEXbZZRdjRqm\/iLg+w3MNu3yzLISxOP9znceCQGwLIYGLbdWqYBURYK0ea\/N4ntqK495RRx1leFVhMgWOpbkXxzBlyhRjXRsuzwgsn2CxvldWlnuwEJ5rvMLgEo1zBRGICgEJXFRqSnYGSoBuN\/xSTp061V588cUyaScSCed9hZssKfBPRuFeHMLy5cudizXWLl5xxRVGYJ2gVzbuszksE25YsI9HGu+ZjiIQFQISuDzUlLIIHwGcLyNyWEZXJEd\/wGkzWwS9\/\/77hnsx\/7M4nJ999tnOewwuzC666CIj+MvFWrhJkyZZw4YNnYs1\/zOdi0BUCEjgolJTsjNwAkw2YWxpwoQJ9sYbb5RJnyUF3pc+Swpo0ZR5IcIXbHlE1+tGG21kI0eONMpK8Ir08ccf28UXX+wuWfTOeKW70IcIRIyABC5iFSZzgyOw2Wab2WmnneYSvOaaa9zR\/0G3HNvy4COT1oz\/Wf7Og81p8eLFxkJuUmUpxPbbb89paaA7Fr+fLHRnZwYWx5c+1IkIRIyABC5iFSZzgyXAwm8mneDcme5IgpcDEy+8VhxjVN79KB9PPfVUQ+TYV+\/0008vVxScUT\/\/\/PNuvz12ZSj3gm6IQIQISOAiVFkyNXgC7HyAeypaLrTiCP5caO0wDvXyyy8bX\/z+Z1E7v+uuu4zuWCbXsD1QIpEoUwS2IWLXh0Qi4cbdGjRoUOa5LqJHoNgtlsAV+1+Aym9spYMHjzFjxhhhwYIFpVQYp\/KmyqdbUlD6YshPKBNr3jCTxdpbbbUVpy7geJqAlxecKbNO8NBDD3XP9CECUSYggYty7cn2QAi0aNHC\/vjHPxobqBIYm\/InfMEFFxiOhp9++ml79dVX\/Y8icU7rlHE1duU+8sgj7U9\/+lMZuwcPHmyDk4Etjpo3b27XXnttmee6EIGoEpDA1aTmFDc2BNjnDC8dBLryFi1aVFo2xI2uSm5EsRU3bNgwmzZtmm2xxRbldgl4\/fXXnaAhapQd92R169alqAoiEHkCErjIV6EKEASBVq1aGU6ECXTTIQr+dFlSgAPiJ554wnnc9z8L8\/l7771X6n6LcTdEzrOXctItSauVMGDAANt33329xzqKQOQJSOAiX4UqQEQJyGwREIEcE5DA5Riwko8OAfZDIyQSCWOB89KlS0uNb9SoUalrq3SeT0pfDNGJN3GEbX9wu4XLLb95LOaeO3eutW7d2oUhQ4b4H+tcBCJPQAIX+SpUAYIisOuuuxqBNWJsI4PI+dNGEHBGzOafeN\/3PwvjOR5Y2DGhWbNmljpx5rnnnrObb77ZmD3K\/m8E1gOGsRyyKQ0B3aoWAQlctTDppWIicOmll7ri4kEfjx7uIvnB1Hp8VLJvGguik7dC+2\/27NnGhBhv4gi+Nz1jv\/32W8NLC+7HBg8ebOx\/R\/Ce6ygCcSEggYtLTaocgRFgogWbe+JJH6fD\/oSZbYnfRmYbfvrpp\/5HoTlftWqVsXidiSP9+\/e3rl27lrGNZQ+ffPKJ7b777qU+J8u8oAsRiAkBCVzaitTNYidwySWXOAR07TGG5S6SH+yJdvTRR7s1c6kzLZOPQ\/GPFuicOXOsZcuWRjel36hx48bZqFGjjO5IjrVq1fI\/1rkIxIqABC5W1anCBEUATx60cL788ksbOXJkmWQRkEQiYbTuvv766zLPCn3B3nZ0rXpjayxt8GxasmSJ4aWEa9a9tWnThlMFEYgtAQlcbKtWBaspgUGDBrkkmDVJd5+7SH7svPPOdthhh9mPP\/5oiEny5ynU6gAACfhJREFUVpl\/hbpgYky\/fv2MMUK6Uvfcc88yprAHHILdvXt3O\/fcc8s804UIxJGABC6OtaoyBULgqKOOMlo5jLWxf5o\/0csuu8xd4nF\/+fLl7rzQH4y3ffjhh24mKALnt2f06NE2duxY53Ls7rvvtkSirKNl\/7s6F4G4EJDAxaUmVY7ACTADke10SPjqq682fDpyTujQoYPRWmL3AX83IM8KEfCTiacStvi59957zT+2tnDhQmNiCXbR4txmm204VQglARkVJAEJXJA0lVbsCLDpZ\/PmzQ2XV4899liZ8jGTEh+ViEqZB3m+oAXJPm9M+2dpwE477VRqAfdOO+00++abb6xnz56Ga67ShzoRgZgTkMDFvIJVvJoRoCWEj0ZSYUYigsF5mAKtN8bWunTpYnRT+m1ja5xJkyYZe9oxKcb\/TOciEHcCxSZwca9PlS8HBGgdNWnSxN58801DLHKQRY2S7NOnj02fPt1GjhxpdKt6ic2fP9+8iTIIXePGjb1HOopAURCQwBVFNauQNSFAF6Q3vZ4uy5qklau4HTt2NLpSvfQZL+zXr5+tWLHC+vbta7179\/Ye6SgCRUNAAlc0Va2C1oQAApdIJAw3V+yXxiSTs846y21Fw4JvZik++eSTNmvWLKPl9N1339UkuxrHZfILrbqmTZuGailDjQumBEQgAwISuAxg6dXiJcBuAscee6wDQKsIJ8a33367XXXVVcZecbjGYm0cLSm8nbBJaiKRsAYNGrilBrj+Ovzww50LLWY0Dh482EaMGGHjx4+3GTNmGF79CV988UWZ2Zouwww\/SOfyyy93SwHuvPNOq1+\/foYp6HURiAcBCVw86lGlyAMB1o9NnjzZbrzxRrvtttuMca0rrrjCTcE\/4YQT7JBDDjEWVzdr1sxo5WESsxffffddw8PIhAkTjJbe8OHDja1paBUys3GfffYxZj4SaHGx7IAxv7Zt21q3bt3smGOOMVqLbOXjby0isrQW\/Q6hWezdqVMnYzNTFnZjE3YoFJyADCgAAQlcAaAry2gSwH\/jQQcd5GYqsjwA0WHBt1906KL8+OOPjS5KnB6zBu3tt9+2qVOnuoXW6URxjz32MESRgDD+\/PPPtmjRIsOf5LRp0+yRRx4xWovM4vS3FukmpbXITgGMEyKMtBzJm9mfvB9N0rJaBIIhIIELhqNSEYFyBNg7zmuJde3atbQlliqKtMQQRQLixFIEdjJA4BhH8xwkI6QDBw50k0bYvLRz585uo9Itt9zSOX+m1YabrkQiYXhYqVevXjmbdEMEiolAbASumCpNZY0\/AcbNcBOWOnaHX0w8lfjH7hi3Y8cD9oCjtffSSy+VOlWOPymVUAQqJiCBq5iNnohAZAjQRbnLLrsY\/jPpuoyM4TJUBHJIQAKXQ7hKOioEZKcIiEAcCUjg4lirKpMIiIAIiIBJ4PRHIAIiIAI1IKCo4SUggQtv3cgyERABERCBGhCQwNUAnqKKgAiIgAiEl0D4BS687GSZCIiACIhAiAlI4EJcOTJNBERABEQgewISuOzZKWb4CchCERCBIiYggSviylfRRUAERCDOBCRwca5dlU0ERCB7AooZeQISuMhXoQogAiIgAiKQjoAELh0V3RMBERABEYg8gQIKXOTZqQAiIAIiIAIhJiCBC3HlyDQREAEREIHsCUjgsmenmAUkoKxFQAREoCoCEriqCOm5CIiACIhAJAlI4CJZbTJaBEQgewKKWSwEJHDFUtMqpwiIgAgUGQEJXJFVuIorAiIgAsVCIBcCVyzsVE4REAEREIEQE5DAhbhyZJoIiIAIiED2BCRw2bNTzFwQUJoiIAIiEBABCVxAIJWMCIiACIhAuAhI4MJVH7JGBEQgewKKKQJlCEjgyuDQhQiIgAiIQFwISODiUpMqhwiIgAiIQBkCGQlcmZi6EAEREAEREIEQE5DAhbhyZJoIiIAIiED2BCRw2bNTzIwI6GUREAERyC8BCVx+eSs3ERABERCBPBGQwOUJtLIRARHInoBiikA2BCRw2VBTHBEQAREQgdATkMCFvopkoAiIgAiIQDYESgQum5iKIwIiIAIiIAIhJiCBC3HlyDQREAEREIHsCUjgsmenmCUE9CkCIiACoSQggQtltcgoERABERCBmhKQwNWUoOKLgAhkT0AxRSCHBCRwOYSrpEVABERABApHQAJXOPbKWQREQAREIHsCVcaUwFWJSC+IgAiIgAhEkYAELoq1JptFQAREQASqJCCBqxJR8b6gkouACIhAlAlI4KJce7JdBERABESgQgISuArR6IEIiED2BBRTBApPQAJX+DqQBSIgAiIgAjkgIIHLAVQlKQIiIAIikD2BoGJK4IIiqXREQAREQARCRUACF6rqkDEiIAIiIAJBEZDABUUySunIVhEQAREoAgISuCKoZBVRBERABIqRgASuGGtdZRaB7AkopghEhoAELjJVJUNFQAREQAQyISCBy4SW3hUBERABEcieQJ5jSuDyDFzZiYAIiIAI5IeABC4\/nJWLCIiACIhAnglI4PIMPLfZKXUREAEREAGPgATOI6GjCIiACIhArAhI4GJVnSqMCGRPQDFFIG4EJHBxq1GVRwREQAREwBGQwDkM+hABERABEcieQDhjSuDCWS+ySgREQAREoIYEJHA1BKjoIiACIiAC4SQggQtnvaRapWsREAEREIEMCUjgMgSm10VABERABKJBQAIXjXqSlSKQPQHFFIEiJSCBK9KKV7FFQAREIO4EJHBxr2GVTwREQASyJxDpmBK4SFefjBcBERABEaiIgASuIjK6LwIiIAIiEGkCErgCV5+yFwEREAERyA0BCVxuuCpVERABERCBAhOQwBW4ApS9CGRPQDFFQAQqIyCBq4yOnomACIiACESWgAQuslUnw0VABEQgewLFEFMCVwy1rDKKgAiIQBESkMAVYaWryCIgAiJQDAQkcLmqZaUrAiIgAiJQUAISuILiV+YiIAIiIAK5IiCByxVZpSsC2RNQTBEQgQAISOACgKgkREAEREAEwkdAAhe+OpFFIiACIpA9AcUsJSCBK0WhExEQAREQgTgRkMDFqTZVFhEQAREQgVICErhSFNU90XsiIAIiIAJRICCBi0ItyUYREAEREIGMCUjgMkamCCKQPQHFFAERyB8BCVz+WCsnERABERCBPBKQwOURtrISAREQgewJKGamBCRwmRLT+yIgAiIgApEgIIGLRDXJSBEQAREQgUwJSODWEtOZCIiACIhAjAhI4GJUmSqKCIiACIjAWgISuLUsdCYC2RNQTBEQgdARkMCFrkpkkAiIgAiIQBAEJHBBUFQaIiACIpA9AcXMEQEJXI7AKlkREAEREIHCEpDAFZa\/chcBERABEcgRgaIQuByxU7IiIAIiIAIhJvD\/AAAA\/\/8iMQKVAAAABklEQVQDAAaJAPm5jF4FAAAAAElFTkSuQmCC","height":380,"width":440}}
%---
%[output:0198e7b7]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]  背景（イミプラミン）:\n","truncated":false}}
%---
%[output:67535472]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    プロトタイプ TCA、Roland Kuhn（Geigy、1957 年）が発見。\n","truncated":false}}
%---
%[output:99ff5ef0]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    作用機序: NE と 5-HT 再取り込み阻害。\n","truncated":false}}
%---
%[output:71452322]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    治療域: 150-300 ng\/mL; 中毒 > 1000 ng\/mL。\n","truncated":false}}
%---
%[output:08f764d6]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    TCA 過量投与: QRS 拡大・痙攣・心臓不整脈。\n","truncated":false}}
%---
%[output:5c2bbb0a]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]    DB 内の関連 TCA: NORTRIPTYLINE (FC032) -- アミトリプチリンの代謝物。\n","truncated":false}}
%---
%[output:33d8a29e]
%   data: {"dataType":"text","outputData":{"text":"[07:28:31][INFO]  --- S05 | セクション 7: MACCS キーによるクロスバリデーション  [Stories L2] ---\n","truncated":false}}
%---
%[output:10110d24]
%   data: {"dataType":"text","outputData":{"text":"[07:28:32][INFO]  MACCS キーによる同定のクロスバリデーション...\n","truncated":false}}
%---
%[output:676f555c]
%   data: {"dataType":"text","outputData":{"text":"[07:28:32][INFO]  フィンガープリントクロスバリデーション:\n","truncated":false}}
%---
%[output:368b4c8d]
%   data: {"dataType":"text","outputData":{"text":"[07:28:32][INFO]    ECFP4（Morgan r=2、2048 ビット）: T = 1.000000\n","truncated":false}}
%---
%[output:246a658d]
%   data: {"dataType":"text","outputData":{"text":"[07:28:32][INFO]    MACCS（166 専門家ルール）        : T = 1.000000\n","truncated":false}}
%---
%[output:581f3ed8]
%   data: {"dataType":"text","outputData":{"text":"[07:28:32][INFO]  クロスバリデーション: ECFP4 と MACCS の両方が同一フィンガープリントを確認。\n","truncated":false}}
%---
%[output:0893110b]
%   data: {"dataType":"text","outputData":{"text":"[07:28:32][INFO]    同定信頼度: 最大。\n","truncated":false}}
%---
%[output:55fca195]
%   data: {"dataType":"text","outputData":{"text":"[07:28:32][INFO]  MACCS 同定検索を 55 化合物に対して実行中...\n","truncated":false}}
%---
%[output:979a91b9]
%   data: {"dataType":"text","outputData":{"text":"\r[----------]   2% ( 1\/55) MACCS\r[----------]   4% ( 2\/55) MACCS\r[#---------]   5% ( 3\/55) MACCS\r[#---------]   7% ( 4\/55) MACCS\r[#---------]   9% ( 5\/55) MACCS\r[#---------]  11% ( 6\/55) MACCS\r[#---------]  13% ( 7\/55) MACCS\r[#---------]  15% ( 8\/55) MACCS\r[##--------]  16% ( 9\/55) MACCS\r[##--------]  18% (10\/55) MACCS\r[##--------]  20% (11\/55) MACCS\r[##--------]  22% (12\/55) MACCS\r[##--------]  24% (13\/55) MACCS\r[###-------]  25% (14\/55) MACCS\r[###-------]  27% (15\/55) MACCS\r[###-------]  29% (16\/55) MACCS\r[###-------]  31% (17\/55) MACCS\r[###-------]  33% (18\/55) MACCS\r[###-------]  35% (19\/55) MACCS\r[####------]  36% (20\/55) MACCS\r[####------]  38% (21\/55) MACCS\r[####------]  40% (22\/55) MACCS\r[####------]  42% (23\/55) MACCS\r[####------]  44% (24\/55) MACCS\r[#####-----]  45% (25\/55) MACCS\r[#####-----]  47% (26\/55) MACCS\r[#####-----]  49% (27\/55) MACCS\r[#####-----]  51% (28\/55) MACCS\r[#####-----]  53% (29\/55) MACCS\r[#####-----]  55% (30\/55) MACCS\r[######----]  56% (31\/55) MACCS\r[######----]  58% (32\/55) MACCS\r[######----]  60% (33\/55) MACCS\r[######----]  62% (34\/55) MACCS\r[######----]  64% (35\/55) MACCS\r[#######---]  65% (36\/55) MACCS\r[#######---]  67% (37\/55) MACCS\r[#######---]  69% (38\/55) MACCS\r[#######---]  71% (39\/55) MACCS\r[#######---]  73% (40\/55) MACCS\r[#######---]  75% (41\/55) MACCS\r[########--]  76% (42\/55) MACCS\r[########--]  78% (43\/55) MACCS\r[########--]  80% (44\/55) MACCS\r[########--]  82% (45\/55) MACCS\r[########--]  84% (46\/55) MACCS\r[#########-]  85% (47\/55) MACCS\r[#########-]  87% (48\/55) MACCS\r[#########-]  89% (49\/55) MACCS\r[#########-]  91% (50\/55) MACCS\r[#########-]  93% (51\/55) MACCS\r[#########-]  95% (52\/55) MACCS\r[##########]  96% (53\/55) MACCS\r[##########]  98% (54\/55) MACCS\r[##########] 100% (55\/55) MACCS\n","truncated":false}}
%---
%[output:1544c3c7]
%   data: {"dataType":"text","outputData":{"text":"[07:28:35][INFO]  MACCS 上位ヒット: IMIPRAMINE  (T = 1.0000)\n","truncated":false}}
%---
%[output:212d6816]
%   data: {"dataType":"text","outputData":{"text":"[07:28:35][INFO]  一致: ECFP4 と MACCS の両方が同一化合物を同定。\n","truncated":false}}
%---
%[output:436a8dec]
%   data: {"dataType":"text","outputData":{"text":"[07:28:35][INFO]    最終結論: IMIPRAMINE -- 確定。\n","truncated":false}}
%---
