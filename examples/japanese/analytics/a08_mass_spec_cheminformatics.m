%[text] # A08: 質量分析 x ケモインフォマティクス
%[text] EasyMolKit アナリティクス -- レイヤー 3
%[text] ストーリー: ある製薬 QC アナリストが倉庫から 5 つの薬サンプルのバッチを受け取った。ラベルが水で傷んで読めなくなっていた。各サンプルはすでに実験室の LC-MS 装置で測定されており、生の質量スペクトルが得られている。アナリストはバッチをリリースする前に各サンプルの同定を確認しなければならない。
%[text] プロセスは確信度の上昇する 3 段階で展開される:
%[text] - **段階 1 -- 低分解能検索**（単位質量許容差、0.5 Da）: 候補が複数マッチして曖昧になる（この教材の 200 薬では 1〜2 件だが、ライブラリが大きいほど増える）。
%[text] - **段階 2 -- 高分解能精密質量**（5 ppm 許容差）: わずかな候補のみが生き残る。有望だが決定的ではない。
%[text] - **段階 3 -- 同位体パターン確認:** 特徴的な M、M+1、M+2 フィンガープリントが各未知物質を高い信頼度で 1 つの化合物に絞り込む。 \
%[text] **この教材では以下を行う:**
%[text] 1. `emk.descriptor.calculate`() を使って 200 の FDA 承認薬から精密質量参照テーブルを構築する。
%[text] 2. 5 つの選択した薬物から 5 つのリアルな ESI-MS（エレクトロスプレーイオン化質量分析。詳細はセクション 2）スペクトルをシミュレートする（ガウスピーク形状、同位体クラスター、ランダムノイズ）。
%[text] 3. Signal Processing Toolbox（smoothdata + findpeaks）を使って生スペクトルのピークを検出する。
%[text] 4. 質量許容差で参照テーブルを検索し、低分解能と高分解能での候補数を比較する。
%[text] 5. 分子式から理論的同位体パターンを計算する（13C / 34S / 37Cl 存在比からの M、M+1、M+2 相対強度）。
%[text] 6. 各候補をその同位体パターンと観測スペクトルのコサイン類似度でスコアリングし、最終ランク付きリストを作成する。 \
%[text] 学習目標
%[text] - 精密質量測定が化合物 ID の曖昧さを減らす理由を説明する
%[text] - スペクトルデータに findpeaks と smoothdata（Signal Processing Toolbox）を使う
%[text] - ppm 質量誤差を計算し適切な検索許容差を設定する
%[text] - 自然元素存在比から M+1 と M+2 の同位体強度を導く
%[text] - コサイン類似度で候補をスコアリングしランク付きヒットリストを構築する
%[text] - MS 化合物 ID を S05 のフィンガープリントベースアプローチに結びつける \
%[text] 前提条件
%[text] - A03（QSAR 回帰）修了 -- `emk.descriptor.calculate`() の基本
%[text] - S05（未知物質 ID）修了 -- 類似度ベース同定
%[text] - Signal Processing Toolbox（findpeaks、smoothdata）
%[text] - Statistics and Machine Learning Toolbox（corrcoef、スコアリングユーティリティ）
%[text] - インターネット接続不要 \
%[text] 動作環境セクション 3 と 4 には Signal Processing Toolbox が必要。セクション 5 では Statistics and ML Toolbox（corrcoef）を使用。使うには、各ツールボックスの利用権限が必要。
%[text] **推定所要時間:** 35〜50 分
%[text] データ`data/list/fda_drugs.csv`  -- 200 FDA 承認薬（ChEMBL、CC-BY-SA 3.0）列: ChEMBLID、Name、SMILES、MolecularWeight、ALogP、HBondDonors、HBondAcceptors、TPSA、RotatableBonds
%[text] 参考文献Gross JH (2011) Mass Spectrometry: A Textbook, 2nd ed. Springer. ISBN 978-3-642-10709-2（単一同位体質量、同位体パターン、ESI-MS）
%[text] Kind T & Fiehn O (2006) Metabolomic database annotations via query of elemental compositions: Mass accuracy is insufficient even at less than 1 ppm.  BMC Bioinformatics 7:234.  doi:10.1186/1471-2105-7-234 (化合物同定における質量精度の実際的限界)
%[text] Claesen J et al. (2012) Efficient method for isotopic distribution calculation for a molecular formula.  J Am Soc Mass Spectrom 23:753-763. doi:10.1007/s13361-011-0326-2
%[text] Stein SE & Scott DR (1994) Optimization and testing of mass spectral library search algorithms for compound identification. J Am Soc Mass Spectrom 5:859-866.  doi:10.1016/1044-0305(94)87009-8 (MS ライブラリ検索のコサイン類似度スコアリング)
%[text] Meija J et al. (2016) Atomic weights of the elements 2013 (IUPAC Technical Report).  Pure Appl. Chem. 88:265-291. doi:10.1515/pac-2015-0305 (自然同位体存在比の出典。IUPAC の代表値は 13C 1.07%、34S 4.25%、37Cl 24.24%。13C の代表値には 1.06〜1.13% の幅がある)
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
logSection("A08", "セクション 0: セットアップ", "Analytics L3"); %[output:2661b414]
emk.setup.initPython(); %[output:50387af7]
%[text] メイン実行前に Python/RDKit プロセスをウォームアップする
mol_warmup = emk.mol.fromSmiles("C");   % メタン -- 軽量
clear mol_warmup;
logInfo("A08: セットアップ完了"); %[output:12b29268]
%%
%[text] ## セクション 1: 精密質量参照テーブルの構築
logSection("A08", "セクション 1: 精密質量参照テーブルの構築", "Analytics L3"); %[output:6e36d870]
%[text] **コンセプト:** 単一同位体質量 vs 平均分子量
%[text] 周期表は各元素に 2 種類の「質量」を記載している:
%[text] **平均分子量（MolWt）:** 自然存在比を使った全安定同位体の加重平均。例: 炭素 = 12.011 g/mol（12C は 98.9%、13C は 1.1%）化学者が化学量論と溶液調製に使用する。
%[text] **精密単一同位体質量（ExactMolWt）:** 各元素の最も存在比の高い同位体のみで構成された分子の質量。12C、1H、14N、16O、32S、35Cl、...
%[text] 例: 炭素 = 正確に 12.000000 Da（質量スケールの基準！）。MS 装置が個々のイオンの質量電荷比（m/z）を測定するため、質量分析で使用する。
%[text] なぜこの区別が重要か?アスピリン（C9H8O4）: MolWt = 180.16 g/mol、ExactMolWt = 180.0423 Da差（0.12 Da）は、誤った質量タイプで検索するとデータベース不一致を引き起こすのに十分な大きさだ。
%[text] \[M+H\]+ イオン（ポジティブモード ESI-MS でのプロトン化分子）の場合: 観測 m/z  =  ExactMolWt + 1.00728（プロトン質量）（1.00728 Da = プロトン質量; 電子質量 ~0.00055 Da は無視できる）
DATA_FILE = "data/list/fda_drugs.csv";
rawTbl = readtable(DATA_FILE, TextType="string");
nRaw   = height(rawTbl);
logInfo("%s から %d 行を読み込みました", DATA_FILE, nRaw); %[output:0e8333e3]
%[text] 各化合物の精密質量と分子式を計算
exactMass = nan(nRaw, 1);
formula   = strings(nRaw, 1);
valid     = false(1, nRaw);
logInfo("精密質量を計算中（約 30 秒かかる場合があります）..."); %[output:30c09896]
for k = 1:nRaw
    try
        mol          = emk.mol.fromSmiles(rawTbl.SMILES(k));
        d            = emk.descriptor.calculate(mol, ["ExactMolWt","MolFormula"]);
        exactMass(k) = d.ExactMolWt;
        formula(k)   = d.MolFormula;
        valid(k)     = true;
    catch ME
        logWarn("行 %d（%s）: %s", k, rawTbl.Name(k), ME.message);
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
logInfo("参照テーブル: %d 化合物", nRef); %[output:639e1d43]
%[text] プレビュー
disp(refTbl(1:5, ["Name","Formula","ExactMass"])); %[output:99037e86]
%%
%[text] ## セクション 2: 5 つの未知 ESI-MS スペクトルのシミュレーション
logSection("A08", "セクション 2: 5 つの未知 ESI-MS スペクトルのシミュレーション", "Analytics L3"); %[output:78c794bd]
%[text] **コンセプト:** ESI-MS スペクトルと同位体クラスター
%[text] エレクトロスプレーイオン化（ESI）では、分子がプロトンを獲得して\[M+H\]+ イオンを形成する（ポジティブモード）。MS 検出器は各イオンの m/z を測定する。
%[text] 実際のスペクトルには 3 つの主要な特徴がある:
%[text] 1. 分子イオンクラスター: 精密質量 + 1.00728 Da の \[M+H\]+、M+1 と M+2 の同位体ピークが両側に（由来はセクション 5 を参照）。
%[text] 2. フラグメントイオン: インソースまたは MS/MS 断片化からの低 m/z ピーク。
%[text] 3. ベースラインノイズ: 電子ノイズ + 化学的バックグラウンド。 \
%[text] ここでは各未知薬物の合成スペクトルを生成する:
%[text] - \[M+H\]+、M+1、M+2 のガウスピーク
%[text] - M - 18（H2O の脱離）と M - 44（CO2 の脱離）の小さなフラグメントイオン（リアルな断片化をシミュレート; 薬物が関連官能基を持つ場合のみ --ここでは全てに簡略化して含める）
%[text] - ベースラインに均一ランダムノイズを追加 \
%[text] 合成は決定論的（固定 rng シード）なので結果は再現できる。
PROTON_MASS  = 1.007276;   % Da
MZ_SIGMA_LR  = 0.3;        % Da -- シミュレートした低分解能ピーク幅（FWHM ~0.7 Da）
NOISE_LEVEL  = 0.03;       % ベースピークに対する割合
N_UNKNOWNS   = 5;
%[text] 参照テーブル全体に均等に分布した N\_UNKNOWNS 薬物を選択
%[text] （固定選択 -- rng に依存しない）
unknownIdx = round(linspace(ceil(nRef * 0.05), floor(nRef * 0.95), N_UNKNOWNS));
unknownNames    = refTbl.Name(unknownIdx);
unknownFormulas = refTbl.Formula(unknownIdx);
unknownMass     = refTbl.ExactMass(unknownIdx);
logInfo("選択した未知物質:"); %[output:4a9c5ff7]
for k = 1:N_UNKNOWNS %[output:group:4599f6ec]
    logInfo("  未知物質 %d: %s  (%.4f Da、分子式 %s)", ... %[output:42612e5c]
        k, unknownNames(k), unknownMass(k), unknownFormulas(k)); %[output:42612e5c]
end %[output:group:4599f6ec]
% スペクトルを生成（struct 配列: .mz、.intensity）
rng(2026);   % 再現可能なノイズのための固定シード
spectra = cell(1, N_UNKNOWNS);
for k = 1:N_UNKNOWNS
    mH    = unknownMass(k) + PROTON_MASS;  % [M+H]+ m/z
    fc    = parseFormula(unknownFormulas(k));
    iso   = isoPattern(fc);                 % [M, M+1, M+2] relative intensities
    % Peak positions and relative intensities
    pkMz  = [mH,          mH+1,       mH+2, ...   % 同位体クラスター
             mH-18,       mH-44];                  % 一般的な中性脱離
    pkInt = [iso(1),      iso(2),     iso(3), ...
             iso(1)*0.35, iso(1)*0.15];
    % 有効な m/z 範囲（50 Da 以上）のピークのみを保持
    keep  = pkMz > 50;
    spectra{k} = simulateSpectrum(pkMz(keep), pkInt(keep), ...
                     [max(50, mH-80), mH+10], MZ_SIGMA_LR, NOISE_LEVEL);
end
%[text] Visualise Unknown 1 as an example
figure("Name","A08: サンプルスペクトル（未知物質 1）"); %[output:918fbe8a]
plot(spectra{1}.mz, spectra{1}.intensity, "b-", LineWidth=0.8); %[output:918fbe8a]
xlabel("m/z"); ylabel("相対強度"); %[output:918fbe8a]
title(sprintf("シミュレート ESI-MS スペクトル -- 未知物質 1（ラベル非表示）")); %[output:918fbe8a]
grid on; %[output:918fbe8a]
%%
%[text] ## セクション 3: Signal Processing Toolbox によるピーク検出
logSection("A08", "セクション 3: Signal Processing Toolbox によるピーク検出", "Analytics L3"); %[output:49884af5]
%[text] **コンセプト:** findpeaks と smoothdata
%[text] 生の質量スペクトルにはノイズが含まれる。自動ピーク検出前にsmoothdata() を "gaussian" メソッドで適用し、ピーク形状を歪めずに高周波ノイズを低減する。
%[text] findpeaks() は以下の制約に従ってローカル最大値を検出する:
%[text] - `MinPeakHeight` -- このレベル以下のノイズスパイクを無視
%[text] - `MinPeakProminence` -- 真のピークではないショルダー特徴を除外
%[text] - `MinPeakDistance` -- 隣接する検出ピーク間の最小間隔 \
%[text] 質量分析では、同位体ピークは 1 Da 離れている（一価電荷イオン）ため、MinPeakDistance は 1 Da より少し小さい値にする必要がある。
MIN_PEAK_HEIGHT      = 0.05;   % 正規化強度の 5%
MIN_PEAK_PROMINENCE  = 0.04;
MIN_PEAK_DISTANCE    = 0.8;    % Da -- 同位体ピークを分解するには 1 未満が必要
%[text] 未知物質 1 でデモンストレーション
sp1       = spectra{1};
smoothInt = smoothdata(sp1.intensity, "gaussian", 5);
[pkHeight, pkLoc] = findpeaks(smoothInt, sp1.mz, ...
    "MinPeakHeight",     MIN_PEAK_HEIGHT, ...
    "MinPeakProminence", MIN_PEAK_PROMINENCE, ...
    "MinPeakDistance",   MIN_PEAK_DISTANCE);
%[text] Normalise
pkHeight = pkHeight / max(pkHeight);
logInfo("未知物質 1: %d ピークを検出", numel(pkLoc)); %[output:11dc8b4a]
if numel(pkLoc) > 0 %[output:group:086e0e65]
    logInfo("  検出された m/z 値: %s", strjoin(string(round(pkLoc, 3)), ", ")); %[output:2d78830c]
end %[output:group:086e0e65]
% 分子イオン [M+H]+ = 高 m/z クラスターの最も強いピーク（最高検出 m/z の
% 3 Da 以内）。max(pkLoc) のみを使うと Cl/S 化合物では M+2 同位体ピークを
% 選択してしまう（例: フロセミド M+2 ~ 39%）、中性質量の逆算に
% 系統的な 2 Da 誤差が生じる。
highMzMask  = pkLoc >= max(pkLoc) - 3;
clusterHts  = pkHeight(highMzMask);
clusterLocs = pkLoc(highMzMask);
[~, iM]     = max(clusterHts);
mH_obs_1    = clusterLocs(iM);
logInfo("未知物質 1: 抽出された [M+H]+ = %.4f Da", mH_obs_1); %[output:6ec61327]
%[text] Visualise raw vs smoothed + detected peaks
figure("Name","A08: ピーク検出（未知物質 1）"); %[output:952d5a2f]
plot(sp1.mz, sp1.intensity, Color=[0.7 0.7 0.7], DisplayName="生データ"); hold on; %[output:952d5a2f]
plot(sp1.mz, smoothInt,     "b-", LineWidth=1.2, DisplayName="平滑化"); %[output:952d5a2f]
plot(pkLoc,  pkHeight,      "rv", MarkerSize=8, MarkerFaceColor="r", ... %[output:952d5a2f]
     DisplayName="検出ピーク"); %[output:952d5a2f]
xlabel("m/z"); ylabel("相対強度"); %[output:952d5a2f]
title("未知物質 1 -- 生データ、平滑化、検出ピーク"); %[output:952d5a2f]
legend; grid on; %[output:952d5a2f]
%[text] findpeaks で全未知物質の概算 \[M+H\]+ を抽出。
%[text] グリッドステップ ~0.018 Da は精度を ~50-100 ppm に制限する --
%[text] 以下の 0.5 Da 低分解能検索には十分だが 5 ppm 高分解能検索には不十分。
mH_obs = nan(1, N_UNKNOWNS);
for k = 1:N_UNKNOWNS
    sp = spectra{k};
    sm = smoothdata(sp.intensity, "gaussian", 5);
    [pks, locs] = findpeaks(sm, sp.mz, ...
        "MinPeakHeight",     MIN_PEAK_HEIGHT, ...
        "MinPeakProminence", MIN_PEAK_PROMINENCE, ...
        "MinPeakDistance",   MIN_PEAK_DISTANCE);
    if ~isempty(locs)
        highMzMask  = locs >= max(locs) - 3;   % 分子イオンクラスターウィンドウ
        clusterLocs = locs(highMzMask);
        [~, iM]     = max(pks(highMzMask));     % M ピークは M+2 より強い
        mH_obs(k)   = clusterLocs(iM);
    end
end
%[text] キャリブレーションされた高分解能質量読み取りをシミュレート（セクション 4〜6）。
%[text] 実際の Orbitrap/Q-TOF は内部ロックマスキャリブレーションから ~1 ppm rms で
%[text] 質量を報告する -- グリッド制限された上記の findpeaks セントロイドとは根本的に異なる:
%[text] 質量アナライザー（スペクトル画像ではない）が精度を決定する。
%[text] **モデル化:** 真の \[M+H\]+ + Gaussian(0, 1 ppm) ノイズ。
rng(99, "twister");
mH_hires = (unknownMass + PROTON_MASS)' + ...
           (unknownMass + PROTON_MASS)' .* randn(1, N_UNKNOWNS) * 1e-6;
%%
%[text] ## セクション 4: 精密質量データベース検索
logSection("A08", "セクション 4: 精密質量データベース検索", "Analytics L3"); %[output:6282d1b9]
%[text] **コンセプト:** ppm（百万分率）での質量精度
%[text] **質量分析計は質量精度において大きく異なる:**
%[text] 低分解能（シングル四重極、イオントラップ）: m/z 300 で ~0.2〜0.5 Da 精度 --\> ~700〜1700 ppm。多くの薬物が同じ整数名目質量を共有する。ライブラリが大きいほど、同じ名目質量に一致する薬が増える（この教材の 200 薬の表では、±0.5 Da で 1〜2 件にとどまる。実測は下の出力のとおり）。
%[text] 高分解能（Orbitrap、Q-TOF、FT-ICR）: \<5 ppm 精度（m/z 300 で \< 0.0015 Da）候補を絞り込む（この教材の 200 薬では 1〜2 件から 1 件になる）。
%[text] **ppm 誤差:** （観測質量 - 理論質量） / 理論質量 \* 1e6
%[text] 検索では 2 つの異なる装置を表す 2 つの質量変数を使用する:
%[text] **この検索で使う 2 つの質量変数:**
%[text] - `mH_obs(k)` -- シミュレートスペクトルからの findpeaks セントロイド（~50〜100 ppm）。低分解能 Da ウィンドウ検索に使用
%[text] - `mH_hires(k)` -- シミュレート Orbitrap 読み取り: 真の \[M+H\]+ + 1 ppm ノイズ。高分解能 ppm ウィンドウ検索に使用 \
%[text] **この分離は物理的に正確だ:** 単位分解能検出器はスペクトルピーク位置（~0.5 Da 精度）を報告するが、高分解能装置では内部質量校正によって正確な質量（~1〜5 ppm）が得られる。
%[text] - `LOW_RES_TOL` = 0.50 Da（単位分解能装置をシミュレート）
%[text] - `HIGH_RES_PPM` = 5.0 ppm（Orbitrap / Q-TOF をシミュレート） \
LOW_RES_TOL  = 0.50;   % Da
HIGH_RES_PPM = 5.0;    % ppm
candidateCounts = zeros(N_UNKNOWNS, 2);  % [低分解能, 高分解能]
for k = 1:N_UNKNOWNS %[output:group:4b2332af]
    % 低分解能検索（Da ウィンドウ）-- findpeaks 抽出を使用（~50〜100 ppm）
    lowResCand = [];
    if ~isnan(mH_obs(k))
        mNeutral_lr = mH_obs(k) - PROTON_MASS;
        daDiff      = abs(refTbl.ExactMass - mNeutral_lr);
        lowResCand  = find(daDiff <= LOW_RES_TOL);
    end
    % 高分解能検索（ppm ウィンドウ）-- キャリブレーション済み装置読み取りを使用（~1 ppm）
    mNeutral_hr = mH_hires(k) - PROTON_MASS;
    ppmDiff     = abs(refTbl.ExactMass - mNeutral_hr) ./ refTbl.ExactMass * 1e6;
    highResCand = find(ppmDiff <= HIGH_RES_PPM);
    candidateCounts(k, :) = [numel(lowResCand), numel(highResCand)];
    logInfo("未知物質 %d（高分解能 [M+H]+ = %.4f、中性 = %.4f Da）:", ... %[output:4e34cb05] %[output:3a37cea0] %[output:96065190] %[output:8035a326] %[output:9549627e]
        k, mH_hires(k), mNeutral_hr); %[output:4e34cb05] %[output:3a37cea0] %[output:96065190] %[output:8035a326] %[output:9549627e]
    logInfo("  低分解能 (+-%.2f Da): %d 候補", LOW_RES_TOL, numel(lowResCand)); %[output:12375154] %[output:3b285c81] %[output:898cafa8] %[output:7f864fa0] %[output:54a3c245]
    logInfo("  高分解能 (%.1f ppm): %d 候補", HIGH_RES_PPM, numel(highResCand)); %[output:53f9a152] %[output:7755c8a5] %[output:03dfc9fd] %[output:17fa0efc] %[output:942abfe4]
end %[output:group:4b2332af]
%[text] Summary bar chart
figure("Name","A08: 分解能別候補数"); %[output:4c8f82fc]
bar(1:N_UNKNOWNS, candidateCounts); %[output:4c8f82fc]
legend(sprintf("低分解能 (+-%.2f Da)", LOW_RES_TOL), ... %[output:4c8f82fc]
       sprintf("高分解能 (%.0f ppm)", HIGH_RES_PPM)); %[output:4c8f82fc]
xlabel("未知サンプル"); ylabel("データベース候補数"); %[output:4c8f82fc]
title("候補削減: 低分解能 vs 高分解能 MS"); %[output:4c8f82fc]
grid on; %[output:4c8f82fc]
%%
%[text] ## セクション 5: 同位体パターンスコアリング
logSection("A08", "セクション 5: 同位体パターンスコアリング", "Analytics L3"); %[output:31aabc81]
%[text] **コンセプト:** 構造フィンガープリントとしての同位体クラスター
%[text] 全ての元素は自然界に存在する同位体の特徴的な分布を持つ。M、M+1、M+2 ピークの相対強度は分子の元素組成をエンコードする。
%[text] **主要な寄与（一価電荷有機薬物分子の場合）:**
%[text] **M+1 相対存在比（M の %）:**
%[text] - 13C: 炭素原子 1 個あたり 1.1%（支配的な寄与）
%[text] - 15N: 窒素原子 1 個あたり 0.366%
%[text] - 2H: 水素原子 1 個あたり 0.015%
%[text] - 17O: 酸素原子 1 個あたり 0.038% \
%[text] M+1% ~ 1.10\*nC + 0.37\*nN + 0.015\*nH + 0.04\*nO
%[text] **M+2 相対存在比（M の %）:**
%[text] - 13C^2 の寄与（二項式）: (1.10\*nC)^2 / 200
%[text] - 18O: 酸素原子 1 個あたり 0.205%
%[text] - 34S: 硫黄原子 1 個あたり 4.25%（大きい -- S は識別子！）（生の存在比をそのまま使っている。厳密な比は 4.47%。末尾のローカル関数の注記）
%[text] - 37Cl: 塩素原子 1 個あたり ~32.0%（非常に大きい -- Cl は高度に識別的） \
%[text] 導出: M+2/M = p(37Cl)/p(35Cl) = 24.24%/75.76% = 32.0%。Gross（2011）表 3.2 では 32.7% に近似（差 \< 2.2%）。
%[text] 注意: 24.24% は 37Cl の自然存在比（IUPAC）; 32.0% は M+2 の相対強度（35Cl 単一同位体ピークに正規化）。
%[text] M+2% ~ (1.10\*nC)^2/200 + 0.21\*nO + 4.25\*nS + 32.7\*nCl
%[text] Cl または S を含む分子は異常に大きい M+2 ピークを示す。Cl 原子 1 つを持つ薬物は M:M+2 比が約 3:1 を示し、スペクトルで間違えようがない。
%[text] **スコアリング戦略:** 観測同位体ベクトル \[I\_M, I\_{M+1}, I\_{M+2}\]（正規化）と各候補の理論ベクトルのコサイン類似度。
%[text] **各未知物質:** スペクトルから観測同位体クラスターを抽出し、全高分解能候補を同位体コサイン類似度でスコアリングする。
isoScoreTbls = cell(1, N_UNKNOWNS);
for k = 1:N_UNKNOWNS
    % 候補選択と同位体ウィンドウターゲティングにキャリブレーション質量を使用
    mNeutral   = mH_hires(k) - PROTON_MASS;
    ppmDiff    = abs(refTbl.ExactMass - mNeutral) ./ refTbl.ExactMass * 1e6;
    candIdx    = find(ppmDiff <= HIGH_RES_PPM);
    if isempty(candIdx), continue; end
    % 平滑化スペクトルからの観測同位体強度（M、M+1、M+2）
    sp     = spectra{k};
    smInt  = smoothdata(sp.intensity, "gaussian", 5);
    smInt  = smInt / max(smInt);   % normalise to 1
    obsIso = zeros(1, 3);
    for ishift = 0:2
        targetMz       = mH_hires(k) + ishift;
        [~, bestPt]    = min(abs(sp.mz - targetMz));
        obsIso(ishift+1) = max(smInt(max(1,bestPt-3):min(end,bestPt+3)));
    end
    if obsIso(1) < 1e-6, obsIso(1) = 1; end  % ゼロ除算ガード
    obsIso = obsIso / obsIso(1);              % M ピークに相対して正規化
    % 各候補をスコアリング
    nCand  = numel(candIdx);
    scores = nan(nCand, 1);
    for ci = 1:nCand
        fc        = parseFormula(refTbl.Formula(candIdx(ci)));
        theoIso   = isoPattern(fc);   % [1, M+1/M, M+2/M]
        % コサイン類似度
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
logInfo("未知物質 1 -- 同位体スコアでランク付けした高分解能候補:"); %[output:1d481ae0]
if ~isempty(isoScoreTbls{1}) %[output:group:35ccdd1c]
    disp(isoScoreTbls{1}(1:min(5,height(isoScoreTbls{1})), :)); %[output:9807d432]
end %[output:group:35ccdd1c]
%%
%[text] ## セクション 6: 完全同定ワークフロー
logSection("A08", "セクション 6: 完全同定ワークフロー", "Analytics L3"); %[output:58c248d8]
%[text] **コンセプト:** 質量 + 同位体証拠の組み合わせによる化合物 ID
%[text] **完全ワークフローを順番に適用する:**
%[text] - ステップ 1: 生スペクトルから \[M+H\]+ を抽出（findpeaks）
%[text] - ステップ 2: 中性精密質量を逆算（プロトンを差し引く）
%[text] - ステップ 3: 高分解能質量検索（5 ppm ウィンドウ）
%[text] - ステップ 4: 残る候補を同位体スコアでランク付け（コサイン類似度）
%[text] - ステップ 5: 最上位候補を同定として選択 \
%[text] 最終同定は同定精度を計算するために既知の真の同定（unknownNames に格納）と比較する。
%[text] **S05（未知物質同定）との関連:** S05 は構造情報データベースから未知化合物を同定するためにフィンガープリント類似度（Tanimoto）を使用した。A08 は物理的シグナル（質量スペクトル）を使って、未知物質の構造知識を事前に必要とせずに同じ目標を達成する。実際には、両アプローチは補完的だ: MS は精密質量と同位体式を提供し、FP 類似度は参照ライブラリの SMILES が利用可能な場合に一致を確認する。
logInfo("=== 完全同定ワークフロー ==="); %[output:1b49ab3e]
nCorrect = 0;
resultRows = cell(N_UNKNOWNS, 1);
for k = 1:N_UNKNOWNS %[output:group:7bb259e6]
    if isempty(isoScoreTbls{k})
        logWarn("未知物質 %d: 同定に十分なデータがない", k);
        continue;
    end
    predicted = isoScoreTbls{k}.Name(1);   % top-ranked candidate
    trueID    = unknownNames(k);
    correct   = strcmpi(predicted, trueID);
    if correct, nCorrect = nCorrect + 1; end
    resultRows{k} = {k, trueID, predicted, ...
                     isoScoreTbls{k}.ppmError(1), ...
                     isoScoreTbls{k}.IsoScore(1), correct};
    resultLabel = " 不正解"; if correct, resultLabel = " 正解"; end
    logInfo("未知物質 %d:  真=%s  予測=%s  [%s]", ... %[output:3f6938ad]
        k, trueID, predicted, resultLabel); %[output:3f6938ad]
end %[output:group:7bb259e6]
%[text] サマリーテーブル
validRows = find(~cellfun(@isempty, resultRows));
if ~isempty(validRows) %[output:group:91960a47]
    resultTbl = cell2table(vertcat(resultRows{validRows}), ...
        VariableNames=["Unknown","TrueID","Predicted","ppmError","IsoScore","Correct"]);
    disp(resultTbl); %[output:51b8cfd1]
    logInfo("同定精度: %d / %d = %.0f%%", ... %[output:461e74df]
        nCorrect, numel(validRows), nCorrect/numel(validRows)*100); %[output:461e74df]
end %[output:group:91960a47]
%[text] **使い方の限界:**
%[text] - ここでは RDKit の ExactMolWt（理論値）を観測値の代わりに使っている。実際の測定値には装置の誤差があるので、mH\_obs に小さな乱数（例: 2 mDa）を足して同定精度がどう変わるかを確かめるとよい。
%[text] - 同位体コサイン類似度は 0〜1 で、DB に無い物質でも最も近い候補が返る。「DB に無い」と答えるには、スコアにしきい値を決めて、満たさなければ棄却する。
%[text] - S05 の Tanimoto 類似度は構造の近い類縁体を探す方法、A08 は質量と同位体パターンで分子式を絞る方法で、答える問いが違う。未知物質の同定では両者を組み合わせる。 \
%%
%[text] ## ローカル関数
logSection("A08", "ローカル関数", "Analytics L3"); %[output:47827195]
function spectrum = simulateSpectrum(peakMz, peakInt, mzRange, sigma, noiseLevel)
%[text] SIMULATESPECTRUM  ガウスピークを持つ合成質量スペクトルを生成する。
%[text] spectrum = simulateSpectrum(peakMz, peakInt, mzRange, sigma, noiseLevel)
%[text] **入力:**
%[text] - `peakMz` -- ピーク中心 m/z 値の 1xN ベクトル（Da）
%[text] - `peakInt` -- 相対ピーク強度の 1xN ベクトル（0〜1）
%[text] - `mzRange` -- スペクトル軸の範囲 \[mzMin, mzMax\]
%[text] - `sigma` -- ガウス幅（Da）; FWHM = 2.355\*sigma; sigma = 0.3 Da --\> FWHM = 0.71 Da（低分解能 ESI をシミュレート）
%[text] - `noiseLevel` -- ベースピークの割合としての均一ノイズ振幅 \
%[text] **出力:** spectrum   -- フィールド .mz（1x5000）と .intensity（1x5000）を持つ struct
%[text] **強度範囲について:** ガウス成分はノイズ追加前に \[0, 1\] に正規化される。均一ノイズ追加後（noiseLevel = 0.03）、最大強度は最大 1.03 に達する。これは物理的にリアルだ（ランダムノイズがピーク頂点の上に乗る）し意図的なものだ。厳密な \[0, 1\] 範囲が必要な呼び出し元は後で max(spectrum.intensity) で割ること。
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
%[text] PARSEFORMULA  分子式文字列から元素数を抽出する。
%[text] counts = parseFormula("C20H25N3O2")フィールド C、H、N、O、S、Cl、F、Br、P、I（全て double）を持つ struct を返す。存在しない元素は 0。
%[text] **正規表現:** (\[A-Z\]\[a-z\]?)(\\d\*)
%[text] - \[A-Z\]\[a-z\]? 元素記号にマッチ: 大文字 1 文字 + 任意の小文字 1 文字 --\> 2 文字記号を正しく捕捉: Cl、Br など
%[text] - "Cl" はトークン {"Cl",""} としてマッチ、{"C",""} + {"l",""} ではない
%[text] - (\\d\*) カウント数字にマッチ; 空文字列 --\> 1 として扱う \
%[text] 検証済みの例（RDKit rdMolDescriptors が返す Hill 表記）:
%[text] - "CH4" --\> C:1, H:4
%[text] - "C9H8O4" --\> C:9, H:8, O:4（アスピリン）
%[text] - "C6H5Cl" --\> C:6, H:5, Cl:1（クロロベンゼン -- 2 文字元素 OK）
%[text] - "CCl4" --\> C:1, Cl:4（四塩化炭素）
%[text] - "H2O" --\> H:2, O:1（最後の元素に数字なし -- ガード OK） \
%[text] **エッジケース:**
%[text] - 空文字列 "" --\> 全カウント 0（tokens = {}; ループに入らない）
%[text] - 未知元素 --\> isfield ガードで暗黙的に無視（例: 無機不純物からの "Fe"、"Mg"） \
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
%[text] ISOPATTERN  M、M+1、M+2 の相対同位体強度を計算する。
%[text] rel = isoPattern(fc) fc  -- parseFormula() からの元素カウント struct rel -- \[1, M+1/M, M+2/M\]（M = 1.0 に正規化）
%[text] 近似式（Gross 2011、第 3 章; 炭素原子 \<100 個に有効）: M+1% = 1.1\*nC + 0.366\*nN + 0.015\*nH + 0.038\*nO M+2% = (1.1\*nC)^2/200 + 0.205\*nO + 4.25\*nS + 32.7\*nCl
%[text] **係数の出どころ:**
%[text] - 13C: Gross（2011）が使う慣用値 1.1% を採用し、M+1 寄与 = C 1 個あたり 1.1% とする。IUPAC（Meija et al. 2016 / CIAAW）の代表値は存在比 1.07%（試料による幅1.06〜1.13%）で、12C に対する比に直すと約 1.08%。質量分析の教科書では1.1% に丸めるのが通例なので、ここでもそれに合わせた。小数第 3 位まで書くと精度があるように見えるが、13C の存在比自体に試料差があるので、有効数字は 2 桁と考えること。
%[text] - 34S: 4.25%  自然存在比 --\> M+2 寄与 = S 1 個あたり 4.25% を使う。注意: ここは Cl と扱いが違う。厳密には M+2 寄与も比であり、p(34S)/p(32S) = 4.25/94.99 \* 100 = 4.47% が正しい値になる。4.25 と 4.47 の差は相対で約 5% で、この教材の簡易則（M+1・M+2 の概算）では無視できる大きさなので、教科書の慣例に合わせて 4.25 をそのまま係数に使っている。S を多く含む分子で精度が要るときは4.47 に置き換えるか、同位体パターンを直接計算すること。
%[text] - 37Cl: 24.24% 自然存在比。M+2 寄与 = p(37Cl)/p(35Cl) \* 100 = 24.24/75.76 \* 100 = 32.0% per Cl。注意: 32.0% は存在比から計算した値; 32.7% は Gross（2011）表 3.2 に従いここで使用。差 \< 2.2%。参考文献の「37Cl 24.24%」は生の自然存在比; M+2 係数は存在比ではなく 37Cl/35Cl の比だ。 \
%[text] **相互検証参照値**（1.1% 係数での計算値）:
%[text] - CH4（C:1、H:4）: rel ~ \[1.000, 0.01160, 0.00006\]; M+1% = 1.100 + 0.060 = 1.160%; M+2% = 0.006%（ほとんど検出不可）
%[text] - C9H8O4 アスピリン（C:9、H:8、O:4）: rel ~ \[1.000, 0.10172, 0.01310\]; M+1% = 9.900 + 0.120 + 0.152 = 10.172%; M+2% = (9.900)^2/200 + 0.205\*4 = 0.490 + 0.820 = 1.310% \
%[text] C6H5Cl クロロベンゼン（C:6、H:5、Cl:1）:
%[text] - rel ~ \[1.000, 0.06675, 0.32918\]
%[text] - M+1% = 6.600 + 0.075 = 6.675%
%[text] - M+2% = (6.600)^2/200 + 32.7 = 0.218 + 32.7 = 32.918%
%[text] - M:M+2 比 = 1:0.329 が「Cl 3:1 ルール」を確認（Gross 2011 p.95） \
    m1pct = 1.1*fc.C + 0.366*fc.N + 0.015*fc.H + 0.038*fc.O;
    m2pct = (1.1*fc.C)^2 / 200 + 0.205*fc.O + 4.25*fc.S + 32.7*fc.Cl;
    rel = [1.0, m1pct/100, m2pct/100];
end

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:2661b414]
%   data: {"dataType":"text","outputData":{"text":"[07:35:10][INFO]  --- A08 | セクション 0: セットアップ  [Analytics L3] ---\n","truncated":false}}
%---
%[output:50387af7]
%   data: {"dataType":"text","outputData":{"text":"[07:35:10][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:12b29268]
%   data: {"dataType":"text","outputData":{"text":"[07:35:10][INFO]  A08: セットアップ完了\n","truncated":false}}
%---
%[output:6e36d870]
%   data: {"dataType":"text","outputData":{"text":"[07:35:10][INFO]  --- A08 | セクション 1: 精密質量参照テーブルの構築  [Analytics L3] ---\n","truncated":false}}
%---
%[output:0e8333e3]
%   data: {"dataType":"text","outputData":{"text":"[07:35:10][INFO]  data\/list\/fda_drugs.csv から 200 行を読み込みました\n","truncated":false}}
%---
%[output:30c09896]
%   data: {"dataType":"text","outputData":{"text":"[07:35:10][INFO]  精密質量を計算中（約 30 秒かかる場合があります）...\n","truncated":false}}
%---
%[output:639e1d43]
%   data: {"dataType":"text","outputData":{"text":"[07:35:35][INFO]  参照テーブル: 200 化合物\n","truncated":false}}
%---
%[output:99037e86]
%   data: {"dataType":"text","outputData":{"text":"          Name             Formula       ExactMass\n    ________________    _____________    _________\n\n    \"PRAZOSIN\"          \"C19H21N5O4\"      383.16  \n    \"NICOTINE\"          \"C10H14N2\"        162.12  \n    \"OFLOXACIN\"         \"C18H20FN3O4\"     361.14  \n    \"NALIDIXIC ACID\"    \"C12H12N2O3\"      232.08  \n    \"INDOMETHACIN\"      \"C19H16ClNO4\"     357.08  \n\n","truncated":false}}
%---
%[output:78c794bd]
%   data: {"dataType":"text","outputData":{"text":"[07:35:35][INFO]  --- A08 | セクション 2: 5 つの未知 ESI-MS スペクトルのシミュレーション  [Analytics L3] ---\n","truncated":false}}
%---
%[output:4a9c5ff7]
%   data: {"dataType":"text","outputData":{"text":"[07:35:35][INFO]  選択した未知物質:\n","truncated":false}}
%---
%[output:42612e5c]
%   data: {"dataType":"text","outputData":{"text":"[07:35:35][INFO]    未知物質 1: AMPHETAMINE  (135.1048 Da、分子式 C9H13N)\n[07:35:35][INFO]    未知物質 2: FUROSEMIDE  (330.0077 Da、分子式 C12H11ClN2O5S)\n[07:35:35][INFO]    未知物質 3: MORPHINE  (285.1365 Da、分子式 C17H19NO3)\n[07:35:35][INFO]    未知物質 4: CYPROHEPTADINE  (287.1674 Da、分子式 C21H21N)\n[07:35:35][INFO]    未知物質 5: CAFFEINE  (194.0804 Da、分子式 C8H10N4O2)\n","truncated":false}}
%---
%[output:918fbe8a]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aeydz48cSVr3H1CP3JYGaeZgGWtnNbUWHJC42wfU1Epw4Pye1kI7tRKcfZoLB2gkc+D1aU9IYIlcIfmAWA5cOCxoA3HYnT+AAwesZ+SWxoiVGGkXMWiN3re\/lY6u6OzMqqyuHxmR+bH8ZDzxPE9EPPGJrMxnqm3PL\/4\/fkEAAhCAAAQgAIHCCPyi8QsCEIAABCAAgS0JED40AQqYoU+A9SEAAQhAAAIQ2JoABczWyBgAAQhAYHgCZACBqROggJn6HcD+IQABCEAAAgUSoIAp8NBIGQLDEyADCEAAAsMSoIAZlj+rQwACEIAABCBwCwIUMLeAxpDhCZABBCAAAQhMmwAFzLTPn91DAAIQgAAEiiRAAXOrY2MQBCAAAQhAAAJDEqCAGZJ+Bms\/fPjQJJtSUYxkU9wm\/z7mSNfY93zp3GPTU1aprn02+7Klssmfxqb6bcelc+yi91m\/T0wzhzgmttHf7Ee72jZfm02xu0jbnLK1SZ91NE5xsZXeJpv8GpPGpLp8qci3SdL42+pa47ZjGXdLAnscRgGzR5glTvXq1SuTbPogK0aiOEmJe1XOyr1N5JP09Sm2SzRHl0\/21C+9KYrpkmZs7G+K7\/Kn9jhX2qb+vrrG943dd5zWTkXzp\/2oy55KtMdWvqinrexdojh9Rrr8sismivqS2E9b2deJYtv8srflIFubdM2hedp8TdumOPlTaRvf5m\/mqnFtNtl3Ec2p9XeZg7HDEaCAGY59Viv3\/SArTlLyh175N0WHoT017erLLr\/0tJXeJXFM05\/apWvOpsjeHBf7zVj1o6\/Zah75JVFXK5GtGS9bKk1\/Cf00f+nKWW1TZJdEFvKrr1YiXSI9ivqpaKz6sY26+qlEezqPdNkl0iVNXf2mxHmb9n31Nb9ykUjfdV7Nk0pzvtQnPfVr\/SiyR12t+rcUho2IAAXMiA5zm63oISBJx7Q9QFJ\/qrfFar5U0vhtdM1xyPht5h5brM5Ncpt9bXsut1nj2GNuw0IcNE6ifNVGW+ynrfQoipOuVtLU1V8nWkvSFqP52nyyr5O2uVJbnDO2qe+QutaLonWirlb9VNbtr82XjtV8iklt6GUQoIAp45z2nqU+tJK+H1zFSboS0VypdMX1sWserbVO0nnS+NS+rd41j+y3nSsdp\/2kc0mXTZLGyZ72b6NrznQe6bK1zSW7\/G2+1KYYxUpSe1\/9tuO2mV9rpKKxaT\/Vm760L71LxKHpa7OlMVf+S6P0Nrl0HeR321rRli4oNrJHm3TZYn+bNh0nPUpzjmiPrfxRT9t1dvmUa1O67IqTDymfAAVM+We40w70YdaDojmJbPJFu3SJ7JJo31fbnFNrrZPmujG2OU8zTn3FpCJblHQexUR7s5WvTZpxm\/p91+uaRzloji7\/vu1aS6J19zW35moTzd9ml02+piivVFJ\/ao+6\/FFXm\/al95WufLrGK75NuuJLt4ttlOZeoj228kc9ttEW22hXKxsyXQIUMNM9+6udb\/MgUKxED+CrCTJS+uSmmFTa0o\/+rn1Gf7Ntm6uPLc7TtV6fOWKM5tB8sR\/bV69e3fgbZ12xXfZ1c0Xftq1ybRPN02aXTb51kuavePXXxd\/GF+fU\/BqvftTV7xLFtElX\/DHsXbkrT\/mOkUNzDa0rUQ5dvjZ70xb7mivqtOMgQAEzjnPc6y70QW97aKSLrPP3GZ\/OtW18OrZNX5dbW3y0KY+ox1Zztdmjf12bjtUc6qfxsqV96Ypps8vXFMVtE98cr77Gq72N7DL2Nuv1HRO5pPHKVfbUlurybYqJ8YqVKD7a0nadT3Hyt4l8u4jy0bx951CsxvSNv02c1kilOUfqky6\/Won0ND\/pskukSxSzq8T5dp2H8ccnQAFzfOZZr9j1YZZdslPyLYM1574eRC3Tj9aUchM\/9eNm1Y96s5UvjW361ZdfcdK3la6xXfZt518XrzUkXbnLLr+ka54Y0+WXXTES6VE0Z9MWfc1WcW3SjDtmX\/l0rSef9tf0yybfOrv8qTRjU590+dVKpLdJl68rnziHxikm9mnLJzCJAmbdTSufpPyj3G0HYiDRh7xtJtklipGkMeqnIl+zL1sq0a85U\/sx9Lh22mpd5ZLaoi67\/OqnrfRNorEap7YZK5t8TZG9GZv2Fd+MUV\/2NK5LXxerOeTvGpuzXXlL1uUovySNWbdn+aKkY5p6nFOxUW\/GxL5i2iT6d2m1tubeNIdiFLspLvoVqzGxf5tW4zXPNmM1RhLHaLz6kmhTq7580teJYhQbY6TLFvu0ZREYfQGjG\/Tdkdxo5NPNK5F+I2DkBu05ihhINm1ZMZI4TvHqrxPFpKKxMT61H0OP6zbbuHbTrn6bL9ra2nSM\/Ov68jVFY9pE3CSKb\/NvY2vOoXklTfs2c3aN77JvM\/ehYttyiwzUNmVdHulc0iUarzHSJeqvE8VINGadaI4uv3xtc8gWRTFd47vs6RjNk\/bjmDa7bJK2+Diu2SpeNo2RSI+ivkQxEtnVVyuRTSK9TWKsYqLeFoctfwKjL2C4QbtvQrGJ0h3V7jn2uPYsbPmvCHf5xmbfxFz+2+5ZYyVd49f54pi2GNkkMebY7aa1N\/k35ZuOb+rr+l3zaoyky9\/X3jaHbFH6ztMVp3maPtkk29ibsbGveSSx39bKL2n6ZIvS9KV9xaR99HUE8vSNvoBZh50beB0dfBCAAAQgAIF8CUy6gMn3WMgMAhCAAAQiAVoItBGggLmksulnoRcXF4bAgHuAe4B7gHugxHvg8jU3yt+TL2D6FC+ffvqpnZ2dITDgHpjkPcBnn+df2ffAt771reV\/hI+tipl0AbOpeNFhq9r+7LPP7Pnz5\/by5cus5enTp0qZXA9wTrA9zL1fEld9\/kvKt6RcYXuYz1fkqnfY8uUwssskCxgVLvEcpUeJtrb20aNH9vjx46xFOSp3teS637MS06HYbnuW5Lrfs0\/5wxa2uh9KvA\/0\/BqbTKKAaf5to9hXm8rYDpf9QAACEIAABMZKYBIFzFgPr7mvX\/7lX7Zvf\/vbprbpu33\/MCOVYym5ikBJ+ZKrTuwwAtvDcNWssBUFZBsCFDDb0Mo8Vg+ATz75JPMs6\/RKylUZl5QvuerEDiOwPQxXzQpbUUC2IZB9AbPNZoiFAAQgAAEIQGAaBChgpnHO7BICEIAABKZFYPS7pYAZ\/RGzQQhAAAIQgMD4CFDAjO9M2REEIACB4QmQAQQOTIAC5sCAmR4CEIAABCAAgf0ToIDZP1NmhAAEhidABhCAwMgJUMCM\/IDZHgQgAAEIQGCMBChgxniq7Gl4AmQAAQhAAAIHJUABc1C8TA4BCEAAAhCAwCEIUMAcgurwc5IBBCAAAQhAYNQEKGBGfbxsDgIQgAAEIDBOAocpYMbJil1BAAIQgAAEIJAJAQqYTA6CNCAAAQhAAAIQ6E+AAqY\/KyIhAAEIQAACEMiEAAVMJgdBGhCAAASGJ0AGECiHAAVMOWdFphCAAAQgAAEIvCNAAfMOBA0EIDA8ATKAAAQg0JcABUxfUsRBAAIQgAAEIJANAQqYbI6CRIYnQAYQgAAEIFAKAQqYUk6KPCEAAQhAAAIQuCJAAXOFYniFDCAAAQhAAAIQ6EeAAqYfJ6IgAAEIQAACEMiIQFLAZJQVqUAAAhCAAAQgAIE1BChg1sDBBQEIQAACENhIgIBBCFDADIKdRSEAAQhAAAIQ2IUABcwu9BgLAQhAYHgCZACBSRKggJnksbNpCEAAAhCAQNkEKGDKPj+yh8DwBMgAAhCAwAAEKGAGgM6SEIAABCAAAQjsRoACZjd+jB6eABlAAAIQgMAECVDATPDQ2TIEIAABCECgdAIUMLueIOMhAAEIQAACEDg6AQqYoyNnQQhAAAIQgAAEdiVAAbMrQcZDAAIQgAAEIHB0AhQwl8gfPnx4eeU3BCAAAQhMgcA3v2nmPoWdjnuPky9gKF7GfYOzOwhAAAJNAiE0LfRLJDD5AubVq1clnhs5QwAChRMg\/WEJuA+7PqvvTmDyBczuCJkBAhCAAAQgAIFjE6CA6Un84uLCorx9+9YQGJR9D3B+nN907wE99v\/hH8a7\/\/iuUqu9jlUoYHqe7JMnT+zs7Gwpz549s9evX2cnulnfvHmTXV5trErKVfmXlC+5Hu6zCdtxsNVj\/2c\/++mtn5W53wcvXrxYvqv0ztK7S\/sdo1DA9DzV58+f28uXL5eyWCzswYMH2cn9+\/ft3r172eXVxqqkXJV\/SfmS6+E+m7AdB1s99t9\/\/5du\/azM\/T7QOyq+r54+fartjlIoYHoe66NHj+zx48dLmc1mdnp6mp3cvXvX7ty5k11ebaxKylX5l5QvuR7uswnb8tm+eXO6fOqfnJzc+lmZ+32gd1R8X+ndZSP9NdECZqSnybYgAAEIQKAXgc8\/7xVGUMYEKGAuD4e\/Sn0Jgd8QgAAEIACBTQQy8lPAZHQYpAIBCEAAAocl4H7Y+Zn9eAQoYI7HmpUgAAEIQGA3AoyGwBUBCpgrFCgQgAAEIAABCJRCgAKmlJMiTwhAYHgCZDAaAu6j2cpkN0IBM9mjZ+MQgAAEIACBcglQwJR7dmQ+PQLsGAIQgAAE3hGggHkHggYCEIAABCAAgXIIUMCUc1bDZ0oGEIAABCAAgUwIUMBkchCkAQEIQAACEIBAfwIlFTD9d0UkBCAAAQhAoIWAe4sRU5EEKGCKPDaShgAEIAABCPQlMM44Cphxniu7ggAEIAABCIyaAAXMqI+XzUEAAhAYngAZQOAQBChgDkGVOSEAAQhAAAIQOCgBCpiD4mVyCEBgeAJkAIHrBGaz6316ZRKggCnz3MgaAhCAAAR2IOC+w2CGZkGAAiaLYyCJMRNgbxCAAAQgsH8CFDD7Z8qMEIAABCAAAQgcmAAFzIEBDz89GUAAAhCAQEpgNkt76KUSoIAp9eTIGwIQgAAEtibgvvUQBmRK4OAFTKb7Ji0IQAACEJgwAfcJb34kW6eAGclBsg0IQAACEBgVATazgQAFzAZAuCEAAQhAAAIQyI8ABUx+Z0JGEIAABIYnQAYQyJwABUzmB0R6EIAABCCwXwKz2X7nY7ZhCFDADMOdVSEAgfUE8EIAAhBYS4ACZi0enBCAAAQgMCYCn38+pt1Mey8UMNM+f3bfRQA7BCAwWgIffzzarU1qYxQwkzpuNgsBCEAAAhAYBwEKmDzPkawgAAEIQAACEFhDgAJmDRxcEIAABCAAAQjkSaC9gMkzV7KCAAQgAAEI7ExgNtt5CibIgAAFTAaHQAoQgAAEIDAOAuzieAQoYI7HmpUgAAEIQAACENgTAQqYPYFkGghAAALDEyCDbQi4bxNNbG4EKGByOxHygQAEIAABCEBgI4HRFzAPHz40SRcJ+SRdfuwQgEB\/AkRCIHcC7rlnSH59CYy6gFFh8urVK5NIb0KRTT6J9KafPgQgAAEIQAACeRIYdQGTJ3KyOhwBZoYABCAAgakQe91JhQAAEABJREFUoICZykmzTwhAAAIQuCIwm12pKIUSmHQBE390pB8fSV93hhcXFxbl7du31ibY4MI9wD3APZD3PaDnvM4ottLHJvFdpVb7HKtMuoCJhYuKF+nrDvnJkyd2dna2lGfPntnr16+zE92sb968yS6vNlYl5ar8S8qXXA\/32YRt+Wz\/+7+\/si+\/\/M\/lf4R+8cUXt3pe5n4fvHjxYvmu0jtL765177ZMfLdKY9IFzDbEnj9\/bi9fvlzKYrGwBw8eZCf379+3e\/fuZZdXG6uSclX+JeVLrof7bMK2fLbvvXdiH3zwoZ2cnNz6eZn7faB3VHxfPX36dJtXXVGxFDA9j+vRo0f2+PHjpcxmMzs9Pc1O7t69a3fu3MkurzZWJeWq\/EvKl1wP99mEbflsVbhI9Oh\/8+bdfrZ8nud+H+gdFd9Xendpr2OUURcw8UdD+vGQ9HiA6kuXTbpEumwIBCAAAQhAAAL5Exh1ASP8Kkwk0qOkfemS6KOFAAQgcGQCLHdkApdfoh95RZY7BIHRFzCHgMacEIAABCAAAQgMS4ACZlj+rA6B4QmQAQQgAIECCVDAFHhopAwBCEAAAhCYOgEKmKnfAcPvnwwgAAEIHJ0Afw7m6Mj3viAFzN6RMiEEIAABCEAAAocmQAFzaMLMDwEIQAACEIDA3glQwOwdKRNCAAIQgAAExk9g6B1SwAx9AqwPAQhAAAJHI+B+tKVY6MAEKGAODJjpIQABCEDgEASYc+oEKGCmfgewfwhAAAIQgECBBChgCjw0UoYABIYnQAblEuCvUJd7dmnmFDApDXQIQAACEIAABIogQAFTxDGRJASaBOhDAAK7EnDfdQbGD0mAAmZI+qwNAQhAAAIQgMCtCFDA3AobgyAAAQhAAAIQGJJAtgXMw4cPe3HpG9drMoIgAAEIQAACECiCQLYFTKTXXqBELy0EIAABCEAAAlMkkH0B0zwUFTSSpp0+BCAAAQhAoC+Byf5V6r6ACojLuoCJhYpaSeT56tUrU18iPdppIQABCEAAAhCYBoGsC5hYnMQ2PZI2W+pHhwAEIACB7AiQEAT2RiDLAkbfrOxth0wEAQhAAAIQeEfA\/Z1CUzyBLAuYPt+uUOQUf++xAQgcnwArQgACoyGQZQET6cYiJbapXUWOpOmLMbQQgAAEIACBdQTc13nx5U4g6wJGBYoAqpVIl6S6+ggECiFAmhCAAAQgsCcCWRcwbXukeGmjgg0CEIAABCAwLQJZFzDxx0Nq20RHRUEjCj2FMAhAAAIQMP4NmHHcBNkWMCpMNkksasZxFOwCAhCAAAQgAIG+BI5ZwPTNqXdcLHB6DyAQAhCAAAQgAIFREMi+gNG3LOtIb\/KvG4sPAhCAAAQgkD8BMmwjkHUBkxYn0ttE38K0bQwbBCAAAQhAoIvAxx93ebCXQiDbAkbFSrM4UV8iuLGVjkAAAhCAwOEIMDMEciSQbQHTp0BRjAqdHMGSEwQgAAEI5EXAPa98yGY3AlkWMCpKJHFrUVcrkV2tRDoCAQiMmQB7gwAEIHCTQJYFjL5ZkcQCRbpSVytp6uojEIAABCAAAQhMh0CWBUzEH4uV2FdBI4l9WggcgwBrQAAC4yTw+efj3NdUdpV1AaNDiEWM2lTk6yMqeCRdsfJJuvzYIQABCEAAAhDIj0CWBYwKilQittQWdRU10d9sFSO\/RPq2\/mb8MH1WhQAEIAABCECgSSDLAkZJquiQSE9FtlTaCpM0vq+uOfvGEgcBCEAAAhCAwLAENhYww6Z3+NVVAEkOvxIrQAACEIAABCCwLwJFFDAqMCRtm971mxONl3TN37YmNghAAAIQKJPAEf9P1GUCKijrLAsYFRSRofRUov3Y7cXFhUV5+\/atITDgHuAe4B4o6x7QeyOemQqZn\/+8rPxj7pva+K5Sqz2PVbIsYFLYuXwz8uTJEzs7O1vKs2fP7PXr19mJbtY3b95kl1cbq5JyVf4l5Uuuh\/tsFsX28j+6SnkeHPMzpveL1vvJT\/7Dvvrqq1s9L3O\/D168eLF8V+mdpXeX9jxGyb6AyQX68+fP7eXLl0tZLBb24MGD7OT+\/ft279697PJqY1VSrsq\/pHzJ9XCfTdiWzVbPx5OTk+Uz8oMPPrTT09Olrs\/4NpL7faB3VHxfPX36NJfX6N7zyLKA0bcuUbTjqHe1imkT\/egpjpEeY2STLpt0iXTZuuTRo0f2+PHjpcwuv3vUjZ+b3L171+7cubP8UOaWWzOfknJV7iXlm0muve7DknLlPjjtdabidBs51r2gZ7zyUyHz3nsnt9rTsXJVnrcRvaPi+0rvLhvprywLGBUTUcQ96m2t\/OskjkljZIt96ZLYp4UABCAAAQhAIH8CWRYwXdj0TYmky48dAlcEUCAAAQhAYNQEiilgVLjomxJJeiLNfupDhwAEIAABCEQC7lGjHQOB7AuYWKDEthDopAkBCEAAAhCAwAEJZF3A6FsX7V1tFPUl6qtFIAABCEAAAhAYC4H++8i6gInb0LcvUVS4SNSPfloIQAACEIAABKZFIMsCRgWKpHkUsqlwkUhv+ulDAAIQgAAEdiHA2HIIZFnAqECRpBhVsKQ26bKlMegQgAAEIACBvgTc+0YSlyOBLAuYNlAqWJp22ShimlToQwAC5RIgcwhAoC+BrAsYFSibNtInZtMc+CEAAQhAAAIQKItAtgWMvlnpK2UhJ1sI5EuAzCAAAQiUQiDbAkYA9e2KpEuPPvkRCEAAAhCAwCYCs9mmCPylEMi6gCkFInnuiwDzQAACEIAABPoRoIDpx4koCEAAAhAonID7agOz2UpHK5NA1gVM\/DMwQtumyybfvoR5IAABCEAAAhAog0C2BYz+fEtfKQM1WUIAAhCAAARGSWCQTWVbwIhG8xuWZl8xCAQgAAEIQAAC0yOQdQGTHoeKF30jk9rQIQABCEAAAnZLBO63HMiwLAhkWcCoWJGIkFpJqqufinwIBCAAAQhAAALTIZBlAaNvWiQ6hthGXf2myIdAAAIQGIgAyxZEYDYrKFlSXUsgywKmmXEsWPStS9NHHwIQgAAEIACB6REoooCJx6JChiIm0qCFwDsCNBCAAAQmSCDrAkYFS\/NM2mzNGPoQgAAEIACBdQRms3VefCUQyLqAKQEgORoIIAABCEAAAkcnQAFzdOQsCAEIQAACEIDArgTKL2B2JcB4CEAAAhCYBAH3SWxzMpukgJnMUbNRCEAAAhCAwIpA6RoFTOknSP4QgAAEIHArAu63GsagTAhQwGRyEKQBAQhAYFoE2C0EdiNAAbMbP0ZDAAIQgAAEIDAAAQqYAaCzJAQgMDwBMoAABMomQAFT9vmRPQQgAAEIQGCSBChgJnnsbHp4AmQAAQgMQeDjj4dYlTUPQYAC5hBUmRMCEIAABLImMJtlnR7J9SBAAdMD0hhD2BMEIAABCECgZAIUMCWfHrlDAAIQgAAEJkpgoAJmorTZNgQgAAEIQAACeyEw+gLm4cOHJllHa5N\/3Vh8EIAABCAAgaMRYKErAqMuYFSYvHr1yiTSr3adKF32JAQVAhCAAAQgAIHMCIy6gMmMNelAAAIQKJ1A0fl\/\/nnR6ZN8gwAFTAMIXQhAAAIQgAAE8icw6QJGPz7Sj5fyPyYyhAAElgS4QGDPBNz3PCHTHY3ApAuYbShfXFxYlLdv3xoCA+4B7gHugbLuAT3z0zNr9lNfyXp8V6nVHscqky9g9C2MDje20tvkyZMndnZ2tpRnz57Z69evsxPdrG\/evMkurzZWJeWq\/N\/lC9s93\/clceU+OOwz7xj3wk9\/+jP72c9+evU51rP+iy++uOrrjPvIMXLtk0dXzIsXL5bvKr2z9O7SPscoky5g9OMjiQ42ttLb5Pnz5\/by5culLBYLe\/DgQXZy\/\/59u3fvXnZ5tbEqKVflX1K+5Hq4zyZsy2Z7enpqv\/7rv3T1jNSz\/jbPzNzvA72j4vvq6dOn2uYoZdQFjIoSfbMikR5PUP2o920fPXpkjx8\/XspsNjN9EI4ulx++dWvevXvX7ty5k2VuzbxLylW5l5QvuZ4e7DMA27LZvvfeiZ2cnFzdH3b5S5\/vbSX3+0DvqPi+0rvrcpuj\/D3qAkYnpsJFIj3Kpn6Mo4UABCAAAQhAIE8C2xQwee6ArCAAAQhAAAK3IHD5ZfotRjEkFwIUMLmcBHlAAAIQ2JLAN79p5r7lIMIHIMCShyBAAXMIqswJAQhA4MAE3M1COPAiTA+BjAlQwGR8OKQGAQhAYB8EmAMCYyRAATPGU2VPEIDA6Am411sMoW65bibgfjPG\/aYNSxkEKGDKOCeyhEDBBEgdAhCAwP4JUMDsnykzQgACEDg4Afd6Cfe65QqBqRGggJnaiU9wv2wZAmMm8PnnY94de4NANwEKmG42eCAAAQhAYMQE+Hdgyj5cCpiDnx8LQAACEIAABCCwbwIUMPsmynwQgAAEjkDA\/QiLjHAJvnUp6FA3pEoBswEQbghAAAIQgAAE8iNAAZPfmZARBCAAgd4E3HuHErgdAaIzJ0ABk\/kBkR4EIACBLgL8OKSLDPYpEKCAmcIps0cIQKA8Aj0yVgHj3iOQkE4C7p0uHJkToIDJ\/IBIDwIQgEAbAf79lzYq623u6\/14yyJAAVPWeZEtBI5FgHUgAAEIZE2AAibr4yE5CEAAAusJuK\/344XAWAlQwIz1ZEvfF\/lDAAIbCXzyycYQAiAwWgIUMKM9WjYGAQiMmYD7mHfH3iCwmQAFTDsjrBCAAAQgAAEIZEyAAibjwyE1CEAAAusI6K9Ry++uK7Itgchv23HEryNwPB8FzPFYsxIEIAABCEAAAnsiQAGzJ5BMAwEIQAACwxPYlAHfumwiVI6fAqacsyJTCEAAAlcEQqhVXsg1B67TI0ABM70zZ8cQgMDBCDAxBCBwLAIUMMcizToQgAAE9kwgfvvivueJJzSd+4Q2O7KtUsCM7EDZzrQJsHsIQKCbgHu3D095BChgyjszMoYABCCwJBC\/gVl2uEBgYgQoYCZ24IfdLrNDAALHIOB+jFXGv8bHH49\/j2PeIQXMmE+XvUEAAhCAwFoCn3++1o0zYwKjKmAy5kxqEIAABA5GwP1gU49u4vTHbqk+uo1OYEMUMBM4ZLYIAQiMj0B8+cZ2fDtkR0ckUORSFDBFHhtJQwACEIDANgTc26Pd2+1Y8ydAAZP\/GZEhBCAAgU4Co\/gGpnN3OCDQTYACppsNHghAAAIQgAAEMiUw+gLm4cOHJuniL5+ky48dAhAYPYHiNuh+PWX36316EJgCgVEXMCpMXr16ZRLpzQOVTT6J9KafPgQgAIHcCfBvmfQ\/IX7c1p9VCZGjLmBKOAByhICBAAJbEnDfcgDhEBghgUkXMPrmZYRnypYgAIEJEEi\/TeAfY7vdgacMbzcDo4YkMOkCZkjwGa1NKhCAQIEEePkWeGikvFcCFDCXOPXnXzZ9G3NxcWFR3r59awgMuAe4B4a6By4fW\/bzn6bk4RIAABAASURBVNf8U32ofEpYV5yaebbZmjEl9uO7Sq32OFYZvoAZmGyf4kUpPnnyxM7Ozpby7Nkze\/36dXaim\/XNmzfZ5dXGqqRclX9J+ZLr4T6bubD9yU\/+w7766qvlZ\/3LL\/\/zSte9GiWXXGM+m9pD5\/ujH32hR\/mSWczliy++WBaCsd+3PXSuffPoinvx4sXyXaV3lt5dy42P8DLpAqZv8aJzf\/78ub18+XIpi8XCHjx4kJ3cv3\/f7t27l11ebaxKylX5l5QvuR7us5kL2y+\/\/NBOT0+Xn\/X33\/+lK133apRcco35bGoPne+HH35oJycnS2YxF9n+\/d9rjtHWpz10rn1yUEyX6B0V31dPnz7VK2yUMuoCRj8WUpEikR5PUP1UV18SbW3to0eP7PHjx0uZXf7wWQ+P3OTu3bt2586d5cMst9ya+ZSUq3IvKV9yPT3YZyAXtnoRv\/feyXKfqa57NUouucZ8NrXHyNcufzXzuDQtOTbt6\/rHyHXd+pt8ekfF95XeXdrjGGXUBYwOTIWLRHqU2FebSvTTQgACEMidQPz3Xy7\/e8rch8i2vDXFKs262U996PkTGH0Bk\/8RkCEEhiHgPsy6rAqBXAiogHHPJRvy2JYABcy2xIiHwEgIfOc7ZiGUuxkyrwnoJVxrXCEwLQIUMNM6b3YLgSsCIZiFcNVFKYgA\/3BdQYdFqgcjQAFzMLRMPG4CZe\/Ovc7\/n\/6pbrmWTcC97PyPkb179yru3T48+RKggMn3bMgMAhCAwEYC\/AhpIyICRkqAAqbQgyVtCEAAAhCAwJQJUMBM+fTZ+2QJuNdbD6FuuZZFwL2sfHPI1t2Mb6tyOIn95XDLAmZ\/CTATBCAAAQhAYCgCKmrch1qddXchQAGzCz3GQqBQAiGY6cGt9N11RUojMJ+vMnZf6WiZEyC9vRGggNkbSiaCQFkEPvmkzte9brlCYIoEVMh\/73tT3Hn5e6aAKf8M2QEEtibAvyOyNbKsBrib6cWrpGLrrt5GIaCFQFWZnZ+3ODBlTYACJuvjITkIHIaA+2HmZdbjEHA\/zjpjWyX+\/6Pa9sW\/idRGJW8bBUze50N2EDgIAfd62vm8bo92ZSEIZEaAb7AyO5At0qGA2QIWoRAYEwEe3GM6TfZyWwK\/+Zv1SHcz91rnWgYBCpgyzoks90OAWRICsYBJTKgFEUjPL9UL2gKpQmAnAhQwO+FjMATKJOBuxkuv3LMrM\/M8s14szOJnwT3PHMmqnQAFTDuXw1iZFQIZEHCvk9BDW8IfXqx5cB03gXV\/8+6HP6z37l63XMsgQAFTxjmRJQT2RsB9NZX+Vob7qo9WLgH3cnMfOnMV8hL3oTNh\/S4CbXYKmDYq2CAwEQJ6aE9kq6PaZvPc1Hcf1RbZDAQ2EqCA2YiIAAiMi4D7aj+8+FYsStfcS9\/BYfN3Xz+\/PgvdP2ZaPxbvMAQoYIbhzqoQGJSAHtaDJsDiEBiAAPf9ANAPuCQFzAHhMjUEciXAgzzXk2nPK7W6pz30vgTczdbd9\/K5952NuBwIUMDkcArkAIGBCPDQHgj8Dsu63xysc7xpxbINAf2Ddu7bjCB2aAIUMEOfAOtDIAMC7uuSwJcbgWbBor9NlluOJebjXmLW082ZAma6Z8\/OJ0wgvgBjO2EURW697dz4A6hFHiVJ70CAAmYHeAw9DgFW2S8B9\/3Ox2zHJeB+c722guZmFBYIjIsABcy4zpPdQGAjAf3Lu+mPHPTyc984jICMCKTnF9NyjxptFwHd612++bz2VFXdcs2fAAXMxjMiAALjIhDC9f3ooe5+3UavPALu5eWcU8b6HOSUD7lsJkABs5kRERCAAASyIaBv0JovW\/Xds0kxu0RCMHPPLq3xJ3TgHVLAHBgw00MgdwJ6+eWeI\/mtCLivdLT9EpjPzVQg7ndWZjsUAQqYQ5FlXghkSMC9Tmo+r9t45aEdSeTfups1i875PP+8B8jwxpJNbs2ATf5mPP1hCVDADMuf1SFwVALu7cuF0G7HmieBrhete575Dp2Vu1kXs6FzY\/3bE6CAuT07RkKgOALf+56ZHuTz+Sp1\/Qukqx7a3ggcYKIQDjDpBKbUN4y67\/tstarM3PtEEjM0AQqYoU+A9SFwRALu7Yu5m4XQ7sOaDwH39bm4r\/dP1eveb+exmP\/mN81C6DeGqOEIUMAMx\/7Gyu7XTe5m7rXNvW7Tq7uZu5m7mXvqMXM3c79u6+q53\/S437RFi7tZCLG3at1XujR3XdvF\/abd3czdzL3dd9NaW9zrVtcQdDVzN3M3c1\/1a62+utdtvIZQayHUra7uZu7SusW99rmbude6ru66riQEM\/dVX5q7ritxX+mp5l733Fete63r6m4Wgpm7eldypbjXaghmIZh1\/ZdoCGbuZu51vK7uZu7SanE3czdzr\/vp1d3Mvba41228uteau5l7rbdd3dustS0EM3cz97rfvLpft7iv+u61HoKZe603r+5m7rXV\/Xpb965f3Vd995XeprmvrO4rvam5ryzuK12au139AdO2M5Ttj\/9YkSu5uDhZdS4198vL5W\/3y8u73+5m7mbu7wxJE0LdcTdzr\/W2q\/t1q\/v1fuy5m4UQe9db9+t99dx1NXO\/3ta961d3M3cz93b7dWt7TwzlcTdTEfONb5idn5u5y7oScZWsLGbuae+67n69n\/bc016tu5u51zrXbgIUMN1sju75znfM9IH5hV9YfXjUPz9f9fWhkj+EOlb+KM+endj3v\/\/+Mu8Qar\/mVLzGVZVZCPVc6rubnZ\/XcZrj\/NxMsefntU0xEvlkV6v5qqqeQ\/0QzEKo+3p4Kj6K\/NLdV\/NWVT33r\/3a6TLXqrLlL8VJNEZrqFVfkuoh2DLHqqpb+bWuYjROfbVVVa+jflPkjzaNq6o6f+mya69VZRbnDcHsd37n1M7Ovm6\/+qsny\/Xt8tf5+fU1NF6iOdRqHulRZJPIfn5upjyirhj5Lqdd2uWTyCZfFNlCqHM7P6\/XjzFq5V8szL773Q\/s93\/\/ZPkQjmPVav7ZTNeVzOe1HverOSTudsVAY8\/PbTmf1pFUVd2vquvjz8\/rcZqjqsyqqo7THBoX2\/Nzs\/NzM70I3M1CWO2nqmo9hNVYjdOcasVNcn5uFoItzyT6tMb5eT1eMe7X59B4xchn735VVR0T7YqRX33paiW6bz\/99N7y5aK+1qyqeq0YF8eplV8in5YKwZZMZXM3Oz+v15Vfttien9f2uIZaSVVplm4Job6vqsrs7t36nn3vvfo+qKp6Tq2huc7Pzc7Pa5v6EvmUR1XZkqn6skeJe4r9qqrHx3tH8YqRv9lqXtljjPqKOT+v+YmtPmO6b+3yV1XVdsVonHu9t\/NzsxBqXXbNU1WrvmzudV7yxf5sdjnpht\/zudlstgpyt+V5aQ5JVZmdn5v99m+fLJ8HylX7kS+ulfaln5\/b8nMjXTES6e5mVVX74h41T\/RJD8EsBLMQVjmhrQhMvoB5+PChSVZIhtPczdzr9UOoW131cHA3czcLQZb6pq+11fVP\/uTE9HDVh0ofEnmqSlezEOoPuD4cIZiFYMtiSXMrwt2WH1Tp+nmx2hDMQjBzV8\/M3ayqVnHu1+esKrMQzEIwC5eiUSGYuUurxykv97ofc40fVPfaHsKqDcHM3czdLITVvjWPokIwC8HM3ayqZDELwUx\/1kM9d7MQzNzNQjALwayqzNzN3M3c67xirFqJuFSVtHrNEFYvWlmVs2Kkh2DmLs3M3SyEWtc1BLMQpNXiXrcaG8JNXfNWlVlVmVWVmbuZu1kIZu5mVVXnW1V1617PEa9VZfbZZ6eXBcyHy9gQzNzNQogRN9vZ7LotBLOqsuVDt6pqXwi2vD\/c676uOoMQ6ntAD+AQZK3jqsqsqmx5DopzN3Ov\/e5m7nXcn\/5p\/ZJVYah7UxHutc+9ziEEsxDkMQvBzL3WdRXHOC4EsxDM3Ovx8kvi+iGoZ+Zu5l7rGltVdbx7bdPVXddaQjBzN3M3c7dl4a185a2qeqz0EMzcpZm5121VmVWVmbtdFQRVZVZVNTflH4JZCGZVZeZuVlX1nO5m7mZVZeZuG3\/NZnVIVdXj6159DaFez90shNqmtSXudV\/XEMyqqo5VX+Ku60qqyszdzL2OC8GsqszczUJYxUlz19XM3ayqaj1eq6rW0hxUzIZgS1Y6N0t+uZuFUO8tnpu7WVXVthBWwZozBLOqWtna\/vXilXelzWYrPdXc6\/1qbvfaU1VmIZi5m4Vg5m4Wgpm7WVWZhWDLz4C7WQhmVWVWVWYhrJ6\/7vVc7mbuZiHYcoysYqC9xueZbMiKwKQLGBUur169Mon0FZaytaraLf8Q+o933xyrD+G6KPebXvebti6L+3WPu5n7dVtbz722utdtenVPezd195u2fVjcd5\/Fff0cbQ\/yv\/zLm2Pcb9rWWdxvekNY2dxX+ibNfVNEf38I3bEh1C8l9+6YTR73TRHt\/hDa7Zuss1l7xCefrOzuK700zb0943XPEffrY0K43lfv\/FzXzTKbmc1mm+P6Rrh3R7q3+0Ko7e51y7WdwFgLmPbdYh2EgPsgy452Uffbb202Mzs\/vzl+Nrtpw5Ingfk8z7wOnZV7\/xXc+8c2I\/\/oj8wkTfsx++7XV2v7j47rEdPsUcBkdO7uGSVzxFRmM7PZ7IgLTnip9L\/SUwzzedpD34bAbLZN9O6xvMy2Zzib9R8zm\/WPHWdkObuigOl5VhcXF3Zomc3WJ\/Mrv3KxPuCW3tnslgMvh52cXNwoPmSbzy+dPX5rT4rf13\/xzOc3F53NapvWqbX6OpvV7aGuzfXWrTObrfPuzyfeXffxb\/3WzbPc38rjnWk+P9ze2u6hrjOU\/TaZpGvMZmbq\/97vbX8vaNxstj4DxcTPuvTZbH18m3c+X1k1x6rXrSmu675vs0eWGjebdc8bPX3jYvx8HrXNrebWebTl2ce2eYVyI36x3NSPk\/lHH31kjx49sidPntjZ2dlB5csvv7vclG5YiTqnpz+2Dz74rqn9r\/\/6dPlwUf\/rXz9b2qXLp1iNkUiXRLt0iXwS6an8z\/98y95\/\/\/tXpjRGc6R96ffufbqMl\/7hh9815aXB6mue09PP7N\/+7WyZs\/qyS04v96K8Y6xsb958Zj\/5yfftD\/7gW8u9yRdFfonGyaZ1Hzyo42TT3LIrRrpY\/Mu\/1Ixki\/LmzY8VdpVz0665lgGXl+hLbZfmq71IjzFRVyuJY6JfbJSzfKkoLorsitcZRF1jZFO\/KbLLH\/ervmLUav\/SNbdaxUhXvPrS\/\/APu+9hnZlYaZzmU7zGpSK7RD6JfDFeehTFSI+t9CiyxTHSJdGnObUP2WJM9Mkmn+zxPlBfdo1TK5FfrWwS6fG+U188NE6SxipG\/XQ99TVe42RXq\/GK1Xj5\/uZvvn9176ovu2KjaIzssa85FSObfHEv6itGNsWoffDgyXLuDy6fAfJr7a4z\/Pa3z0x+icZLNIfGKV\/1pUf8JY5fAAAJYUlEQVSb9CjKQTH\/+79npjX\/8R\/PLD6PlJPGqlW8WuWjVmuplV33u16o6msNxcguiTbF\/Pmf159h2WK8dIliJU09XV+fcc2vONmVu1r1JRorv1qJbG8unzPbPL\/F8hvfeGjKV88nzRMlzq15JWKgtslLtjRW42VT+6\/\/Wj9z5VfuYiW7+opJ5fTyebpN7s1Yvbv0DtO7TGuMSShgNpymDv358+f28uXLg8vf\/\/0j++d\/vrAf\/OAj++EPzf7qry6Wrezq\/+3fPl361f\/rv\/6\/plYS4xWj8VHSvv6QpvqS6I+t5v3BD762XEu2v\/iLj5brSG\/Gq\/93f\/d\/LnOs46VLlKvG1fl8zZSf8tK8mkeivuw\/+tGPr+aXX2OUg2Lk0xrSo6gvu9ZRnPqaS2MVU\/e\/tuShGPUl8kkUq\/y0TrQrV9nll02iNWSPttjKLr\/WSzlGXXGS5nzKRaI4zaEcYpxiNaf6Eu1LrURj1GpMGiOb+vIrF+1Htjiv+tI1t9ZUjHTFK076pvtYMRqneK2lHDSXJM4tXx1X3ycxXnbFK066RHOoTaUe+zXTnLLHGI2Vrn2o1bxqU5FP9shLffk1p1rNJ79a9aM93neyiYfGSRQrm+IUo77yktT2Ok\/5NadajVesxsumVvY0\/zhec0RRrGK0hsbEGO1FMfJLNJf8smkd2WJfa687Q\/klWqOWj5acNY\/6mkvzq9X8av\/szx6bclBMFK2hNZWvJI7VGOUtn85Za8kmibrmVF8x0iWK1bqK0VqySRQnn1pJtGlN6RL54\/rqa44YqzU0n\/zRppiox3nk1562Fa2lsdqz5pVobs0bnxWKkU25xDiN0X4lGtMU5ax4jVOsdI1VX\/NK1xj15d8272a83mEbXnVFuilgehybipjHjx\/bMeQ3fuMjm8\/N1P7u737Ua03Fzuf1GOWoviTVF4vaL3tTFCeZz+uYxaJuFSe7RHoU9SXqq5Uo18WiHqe+JPW39WVrk\/n8+jzNGM0rkV2tRHoU9SVpX\/mpH+2LRb1G7M\/ntmS9WNRtjJ3PV33ZFovVuMVipWuepihesljUcyiHNEY+9dVKUl19yXx+cw3ZU9G8sS9d8ywW9ZrS5VMrkb5O2mIWC7PFwkxzz+ereRUrifNFXXGyqd8m83k9RzNOY6JonHS187nZfF5zkK0pionS5Wva0\/71sY+Xe10sVuspzxijNh0rXbb5vN6TdNkWC7P53Gw+X9mjT36J5lUriT61UWRPRfa030fXmHQdjZEtbReLOkfZ1onGSRaLOj7OO5+vWMkvac6j2Da7bPLN52bzeT2vbOl4+dVv2mVLJfqbbRpzW32xqPcY59Y8i0Wdr\/Qoi0Udp\/58XutxTFerWMliUc+3WNSfNdniGOm7iN5hNsJfky5g4l+f1l+hlj7C82VLEIAABCAAgVESmHQBoxNV4SKRjkBgaAKsDwEIQAAC\/QhMvoDph4koCEAAAhCAAARyIkAB0zgN\/TgpldQd7altaL0rpy77+nwP6405xTZdrc2W+ofQu3Lqsg+RY7pmV15d9nTssXTl0lxLNklfezPuUP22nLRWm102ifxDSdv6skmaOckmadqP1W9bWzZJMwfZJE37Mftd67fZZZMcM790reba6qfSjJUvtZWkU8C0nJZ+pBQlunXI0SY92odslUdbTl32IXPV2jFXtepHyTHfrpy67HEvQ7VdeXXZh8hTuTTXlU33g0R69EuXTSI92o\/Vdq3ZZpdNeUqkHyvHdJ22dWVTThLpMV66bBLp0X6stm1N2ZSPRHrMRbpsEunRfsy2a902u2zKVSL9mHlqra41lU8UxUkUG23SZStNsipgSoOXU766EXPKh1wg0CRQ0j3alWuXvbnXY\/dzzauNQ0m5Kv+S8i0pV7HdVShgWgiqGpW0uLIzKU9JdomtSUj5Tu2DtgYHLggchEBJn7GScj3IYe0+6doZ9MyVrA0q0EkB03Jo+jBJSjhw5SkpIdcW1NmaIlNxlZ5toiQGgZEQ0GdNUsLnrZQ8460hphLlHW1jaClgGqeoQ26Y6E6QgD7ouhck0nNHEPMsIdfcWY4tP90Tuj8Ouq89TK4cJcp3D9MxxTsCYvpOHV1DAdM4Uj48DSB77orvmD9Qe8a11XTiKtlqEMGjJlDK5015lnYQMefY5pp\/7vntwo0CZhd6jIVAJgTG\/JDqgZiQFgK6JyhoW8DswSSuEk0VW+nIcQlQwDR462bUB18iPbqlyyaRHu1DtspD+Uikx1ykyyaRHu25tspRuUqk55Cn8lA+EukxJ+mySaRH+9CtclFOEukxH+mySaRHey6tclJuEukxL+mySaRHe46t8lOeEuk55aicosS8lGO0SY\/2IVvl0ZZTl33IXNetnWO+XTl12dftLzcfBUzLiehgJU2XbJKmfci+8pE0c5BN0rQP3e\/KSXbJ0Pml6ysfSWqTLptE+lIyuSgnSTMd2SRN+xD9tjxkkzTzkU3StB+r37V2m102ybFya1unub76qaRjoj21HVPX+s31ZJP0tTfjDtlvy0vrtdllk8g\/hLStLZukmY9skqa9lD4FTCknRZ4QgAAEIAABCFwRoIC5QlGsQuIQgAAEIACByRGggJnckbNhCEAAAhCAQPkEdi9gymfADiAAgcwI6A90ZpYS6UAAApkRoIDJ7EBIBwJTJ6DipeQ\/WDj182P\/\/QkQuRsBCpjd+DEaAhCAAAQgAIEBCFDADACdJSEAgXYCfPvSzuUwVmaFQNkEKGDKPj+yh0C2BFSMKDm1EukS6RLpm0RxTdk0Bj8EIDANAhQw0zhndgmBQQio+NCfZ5FIl0iXSE+TUl\/21KZ+FNmlq0UgAAEIUMBwD0AAAgcj0Cw4mv2+C7cVN33HEgcBCIyTAAXMOM+VXW0kQEBOBNYVKOt8Oe2BXCAAgeMSoIA5Lm9WgwAEtiBA8bIFLEIhMDECFDADHTjLQgACNYFNRYr8qdSjuEIAAlMnQAEz9TuA\/UPgQASaf96lq9+0p+nI15TUjw4BCEyOwNWGKWCuUKBAAAIQgAAEIFAKAQqYUk6KPCEAAQhAYHgCZJANAQqYbI6CRCAAAQhAAAIQ6EuAAqYvKeIgAAEIDE+ADCAAgXcEKGDegaCBAAQgAAEIQKAcAhQw5ZwVmUJgeAJkAAEIQCATAhQwmRwEaUAAAhCAAAQg0J8ABUx\/VkQOT4AMIAABCEAAAksC\/x8AAP\/\/X7CHSgAAAAZJREFUAwB24BYpD\/5pNQAAAABJRU5ErkJggg==","height":337,"width":560}}
%---
%[output:49884af5]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]  --- A08 | セクション 3: Signal Processing Toolbox によるピーク検出  [Analytics L3] ---\n","truncated":false}}
%---
%[output:11dc8b4a]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]  未知物質 1: 3 ピークを検出\n","truncated":false}}
%---
%[output:2d78830c]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    検出された m\/z 値: 92.101, 118.098, 136.102\n","truncated":false}}
%---
%[output:6ec61327]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]  未知物質 1: 抽出された [M+H]+ = 136.1021 Da\n","truncated":false}}
%---
%[output:952d5a2f]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeydDawdV3XvF8jIdgpSIuNnXOxm6kJQ6eOFiIJtSswNIKUiQQlqBOTycG4IHwJR7IrwWdKcpBa0schLKC0tmMYBaiJeeVJFSypoEiOQQniijaFtKqd1J703sgmEhqq184rbvvnN8bL3Hc85Z86552PPzD\/KOnvttddee+3fno\/lc2+cp\/6X\/hEBERABERABERCBmhF4qukfERABERABERCBIQnIfdYEVMDM+gS0vgiIgAiIgAiIwNAEVMAMjUwTREAERGD2BJSBCLSdgAqYtl8B2r8IiIAIiIAI1JCACpgaHppSFoHZE1AGIiACIjBbAipgZstfq4uACIiACIiACIxAQAXMCNA0ZfYElIEIiIAIiEC7CaiAaff5a\/ciIAIiIAIiUEsCKmBGOjZNEgEREAEREAERmCUBFTCzpK+1RyawZcuWgXOr+BSD+BxvfbzYdztt2ViZDd\/YJMwz1HvliU8vYQ5jtKPISub2Wq9qzNAv1D1uFVuZj88fpi2LE9pCvSzuKOPhnFAvi9\/PtpK5\/eJqrEEExrgVFTBjhKlQkyPAgzEUVgr7rmMPxe3eMuZ62GLvJfgdOXKk13Bux8clN2Qf3g\/bzNz3X3z7Osx4EA5lMq602H8ow8Zlbr85vcbZU3Eevi7FsUn0w7WKepgfOuOeQ6i7LWwHjYe+49BZryjjiKsYIlAkoAKmSET9KAnw0A6FJMO+69gRHqChLdQZ9z4t\/VCYS99b1+mH4nZiIPS9dd37tAj2MvG4ZWOTsrEmsWmRUKfvgn2Q+N68HeTfa5z5Lr18+tmZS979fMKxQb7EQ8I56IPm4YNU9cOXdZCiTp84obgfY+MQ4nl89JXEZH4oK4k1gbkK2SACKmAadJjayhkCPEDP9KppPMCZhzCD1m3eD1t0F\/zQaZGiTr+fsBbSz2cSY6zpQnzXwxb7KOIcqszFlzWr+I7qU7YGa2L3mK6HbajjR5956L0EH2SQX6\/5oZ0YCDZaBH1cQp4I8Yqx3c6YRARiI6ACJrYTUT5nEeAhWhScijbvF8fCPnovKT688SuzYXcJx9HLxH1jamFFrsPkxJxBEsYj\/jD+zMWfdiXCumXzq9rxKxOPyZjrxZb8EXyQ4rgNMDAXF29d9z6tC2MubqPFRutCvyg+RkueLkU\/7Pj0E5+DD\/7eVysCkyagAmbShBV\/xQR4KIYSBgztrjPuOm3YR68qPJCr+uKHf5kwNi4pi4+N+LRlwlhRnEvR3q\/PnFDwDfvo2ELB1k\/wJWd80Gnpow8rzCsKMYo27zNWFF\/ffcKWsaJ\/sY8PUrQP2ycGa\/s8+ui0CLoL\/VCwh310bKFgcwntZbr79WrL5sgmAtMgoAJmGpS1xtgI8FDnQUpAWvro4xSPSXzi0nedfi\/Bp0x6+Y9iL4uPjVi0ZcLYKVnWsK9QGAz76NgmLeQcrkGftWlD+yAd\/6Iwp2jzPmMurOc6rft4i23SQg6s5+uEOmPYaRH0mIScwnw9t152H1crAishoAJmJfQ0d6oEyh6GPDSx90qEsUE+PhdfBH+3hW2\/MfwYLxPGYhT2GQo5hn10bG2U4jnOkgHngJADrQt98qQdJFX9BsXpNU5OvcZkF4FJEVABMymyins2gREtPHyRXg9J7IwjvZZwn17j2PFB0F2IWbT5WLHFr0yKfur3J+DMad0z1N02rpbYnFsYj34o4dgoOmsMmsd6vXyYzzhtL5\/Y7ORKzrHlpXyaQ6AVBQw3Uq8jYwzpNS777AnwEET6ZcI4EvpwrkWbjzPm4ray1ufj63qZHzZ8yoSxpgn7HMRjlD2HccP46IyNEnOWczznleRPDOazD1r66DELOZJrzDkqt\/oTaHwBw4106pjOahjjJkPQz3KQobYEOE\/ONdyA92mLEvoV9TAWOsJ8\/NAR+v0EH4Q5\/YQY\/cbHNUYuRSF20eZ9xhDvjzvPKnFZEz\/yGJcQj7j94uHTb9zHiINvKD5G6+PoVYVYzAv96WN3G3oo2MM+OjYXn4+9KO4zauvxWGPUGJonAlUJNL6A0Y1U9VKol9+gcx00Pmi34fyi3q\/fKy5zkF7j07aTyzDi+fkc74+rrRoXv2HWHORfNl600UeK6\/ayYQ8lnIc97JfpoU+oh75up60qxfll80KfUXSPOcpczYmZQJy5Nb6A6Yedm63fuMZEQAREQAREQATiJNDqAibOI1FWIiACIiACIQHpIlBGQAVMRoWf2\/b7NmZpackkYqBrQNeArgFdA3W8BrLXXCP\/bX0BU6V4ee9732s7duyQiIGugVZeA7r39fyr9zVw9dVX538Ib1oV0+oCZlDxwmFTbT\/wwAO2d+9eO3DgQNSya9cuUlauEzgnsZ3MtV8nrtz\/dcq3TrmK7WTuL+fKOyx\/OTTso5UFDIWLnyO6i9vK2q1bt9q2bduiFnIkd1rlOt6zgums2A57lsp1vGcf8hdbseV6qON1wPOradKKAqb4+y3epw2laYer\/YiACIiACIhAUwm0ooBp6uEV9\/WsZz3Ldu7cabTFsdH7k5lJjnXJFQJ1yle5cmKTEbGdDFeiii0UJMMQUAEzDK3IfXkAXHPNNZFn2U2vTrmScZ3yVa6c2GREbCfDlahiCwXJMASiL2CG2Yx8RUAEREAEREAE2kFABUw7zlm7FAEREAERaBeBxu9WBUzjj1gbFAEREAEREIHmEVAB07wz1Y5EQAREYPYElIEITJiACpgJA1Z4ERABEWgaAf6Cz3HLsWPHDBl33EnEI09kErGrxmzaNTXKflTAjEJNc0RABGInoPwmRIAX7CT+9yqveMUr7I1vfKPRxv6\/LiDHWefa1P89wDCXrQqYYWjJVwREQARaToAChr+avg7\/exX+Kv0mCv+bCM6g5ZeiqYBp+xWg\/U+GgKKKQMMJ8Nfp89fq11Hm5+dP\/29hQr3KXvBHqviGPqPMCeeHOuwbfnlV2p4KmEqY5CQCIiACItBGAv7\/yvO2jQxi3bMKmFhPZmV5abYIiIAIiEAfAmFB4rq34bTw\/5cX6qFPVd3j01adI7\/eBFTA9GajEREQAREQgYYRoHgoFiJhH923jG8vcR9afGgHCbGRQX4ar0ZgMgVMtbXlJQIiIAIiUHMCx48ft5iliHeYAgJfF+K4TkvfhT5FTFF8HDs+3lc7HgIqYMbDUVFEQAREoJUE+K+S7r33XotVDh8+fNa5UFC4MOg6Lf1RhAKlKB4HO3qV+PhJqhFQAVONk7xEQAREQARKCGzatMm2b98erZCfFf6hoHBhyHVa+pMS4lPE0E5qjTbFVQHTptPWXkVABESgL4HhB8855xxbt25dtEJ+w+9q+YxxFR0eh3b5CuqNQkAFzCjUNEcEREAERKCWBCgeQmETYR8dmwv9lX5jQgzE43jra6gdjYAKmNG4aZYIiMAECCikCEyaAMXDIAlzwDfsj6ITAxllrub0JqACpjcbjYiACIiACIiACERKQAVMpAejtGZBQGuKgAi0gQA\/zukl4f7xKfaxuYRjrjOG7i26ZDIEVMBMhquiioAIiIAIREqAH+e4kKLrtPRd6BcLEWyI+6idHQEVMLNjf9bKMoiACIiACEyeQLEo8RXL7F6s+Bgtwhxv0RH67k8\/FMbCvvSVE1ABs3KGiiACIiACIlAjAhQZxYKCPvZwG9jCPuOhhGNFX8awuTAPm2R8BIICZnxBFUkEREAEREAEYiTgBQW5oRdbt2Gn6PC+6\/RdsOGHhDp9BJsLfcl4CaiAGS9PRRMBERCB1hG45BKzmCU8EC8ovGXMdW+xuWBznZY+gn5apMyEgAqYmWDXoiIgAiIgAnUgwLctYZ70kdAmfTYEVMDMhrtWFQEREIFxEZh5nPvuM4tZxgmIb1+QYWOq6BmW2GB\/FTCDGclDBERABESghQQoOsqKFexVcODnUsVfPsMRUAEzHC95i4AIFAmoLwI1JlBWoPh2imPep0Xcz9vQhl4U91M7HgIqYMbDUVFEQAREQAREQASmSEAFzBRha6mJEFBQERABERiKAD\/WKU4os+ET2nvpRb+yPrYqEq5Rxb\/NPipg2nz62rsIiIAIiIBRNPDjHtpx4CDOOOONI6cmxlABs9JT1XwREAEREIHhCKSpWadj1umYdTpmnY5Zp2PW6Zh1OmadjlmnY9bpmHU6Zp2OWadjlqbDrVPiTXGBOWy92PCW8VkKubnMMo\/Y11YBE\/sJKT8REAERaBqBJDG7806zm26qLvgnyYpJUKQQxFt0ioWwRQ+FcQQbLYJeFOwIsb0NfbCF\/aLOOHNdiuNN6690PypgVkpQ80VABERABIYncOONw80Z1r9HdIoEhrxFp2AIW3QXxlywuU5LPxRsCDZv0V2wsW5RfFztcARUwGS8uJiyRv+KgAiIgAhMi8DCgtncXLXV5ubMFhaq+Vb0OnLkyGlPfwd46wPFvtu9HTTufmFLEVMUH8fuutrBBFpfwIxyAQ7GKg8REAEREIGBBKp8q5IkZlX8Bi7WdSgWCfQRRmkR9FkL76ZYcpk1i17rt76A0QXS69KQXQREYJIEFDsjMDdntrCQKX3+nZszm5vr47DyIS8WaFceTRGmRaD1Bcy0QGsdERABERCBEgJ33FFiPGVKkrF++3Iq6rKGosX\/IEtLP3Sg74LddVr6Lj4Xu4uPDdP6XOINM6+NvipgKp760tKSuZw8edIkYlDva0Dnp\/Mb7Rqo+Mgczq1XEXPNNWZJMlysCt5hcRDqTA376IOEOS5FX7cP03qMKnN6XcP+rqKtEqeuPipgKp7c\/Py87dixI5c9e\/bY4uJidMLFeuzYsejyKmNVp1zJv075KtfJ3Ztiu2g8Yyo+Nqu7LSyYJcly\/yQx63SW29RbRuDo0aOlz\/t9+\/bl7yreWby7lk1qUEcFTMXD3Lt3rx04cCCXhYUF27hxY3SyYcMGW79+fXR5lbGqU67kX6d8levk7k2x3WjnnntuxafmkG7Fb2GK\/SHDtcG91\/Oed5S\/r3bt2tVYFCpgKh7t1q1bbdu2bbkkSWJr1qyJTtauXWurV6+OLq8yVnXKlfzrlK9yndy9KbZdtjw2+TZqrPKc59jSq15lS6tW2RI6Evzofqxr1Twu\/BGeTWXCO8rfV7y78G2itLSAaeJRak8iIAIiMHkCmzZtMl6K\/GiCH1GMVf7hH2zH5s224z\/+4\/SPQMYa\/9SvAdQ9Juw5A85i8ice7wpPjTe16WXGL01NbzWtJAIiIAL1JcBLM\/yRuv+oYqXtH\/7hH9qtt95qn7355vxH9SuNVzo\/+4b6wNGjdlron\/rVgFL\/HmOnc\/3sZyeXa4+1PU\/OYCZXUUSLqoCJ6DCUigiIgAjUgQBFjP+IYpzthRdeaNve8Ib8R\/XjjHs61ic\/aduefPKM0D\/1qwGnfSr281wr+g4bu4o\/Z1CHa2WSOaqAmSRdxRYBERABERgngZXFmpszm5vLY6RJ1s7N5bo+6klABUw9z01Zi4AIiIAIjEBgS\/cMZAAAEABJREFU\/8vvsNQSu8mG\/J9Jmv6JjYAKmNhORPmIgAjES0CZ1Z4Axcu1docdNH37YjX\/RwVMzQ9Q6YuACIiACAxHgOIlTYebI+\/4CKiAie9MlJEI9CIguwiIgAiIwCkCKmBOgVAjAiIgAiIgAiJQHwIqYOpzVrPPVBmIgAiIgAiIQCQEVMBEchBKQwREQAREQAREoDqBOhUw1XclTxEQAREQAREoIfDIIyVGmWpJQAVMLY9NSYuACIiACIhAVQLN9FMB08xz1a5EQAREQAREoNEEVMA0+ni1OREQARGYPYFYM0jTWDNTXlUIqICpQkk+IiACIiACIiACURFQARPVcSgZERCB8RNQRBEQgSYSUAHTxFPVnkRABERABESg4QRUwDT8gLW92RNQBiIgAiIgAuMnoAJm\/EwVUQREQAREIFICaRppYkpraAIqYIZGVrcJylcEREAEREAEmkdABUzzzlQ7EgEREAEREIHGE5h4AdN4gtqgCIiACIiACIjA1AmogJk6ci0oAiIgAiIQA4E0jSGLnjloYAABFTADAGlYBERABERABEQgPgIqYOI7E2UkAiIgArMnoAxEIHICKmAiPyClJwIiIAIiIAIicDYBFTBnM5FFBERg9gSUgQiIgAj0JaACpi8eDYqACIiACDSJQJo2aTft3osKmHafv3bfi4DsIiACIiACURNQARP18Sg5ERABERABERCBMgIqYMqozN6mDERABERABERABPoQUAHTB46GREAEREAEREAE4iRQXsDEmauyEgEREAEREIGxEUjTsYVSoBkQUAEzA+haUgREQAREoJkEtKvpEVABMz3WWkkEREAEREAERGBMBFTAjAmkwoiACIjA7AkogyoEkqSKl3xiJ6ACJvYTUn4iIAIiIAIiIAJnEWh8AbNlyxZDztr5KQNjyKmuGhEQgRUQ0FQRiJ1AmsaeofKrSqDRBQyFyZEjRwxBL0LBxhiCXhxXXwREQAREQAREIE4CjS5g4kSurCZHQJFFQAREQATaQkAFTFtOWvsUAREQAREQgQYRaHUB4z864sdH6P3OdWlpyVxOnjxpZSKbuOga0DWgayDua4DnfJLwaY19jvu7ira702Z+trqA8cKF4gW93xHPz8\/bjh07ctmzZ48tLi5GJ1ysx44diy6vMlZ1ypX865Svcp3cvSm29WfLc\/7EiSdp7Ikn\/nmk52Xs18G+ffvydxXvLN5d+Wbj\/hgpu1YXMMMQ27t3rx04cCCXhYUF27hxY3SyYcMGW79+fXR5lbGqU67kX6d8levk7k2xrT9bnvtPe9oqmqyAOW+k52Xs1wHvKH9f7dq1K99rEz9UwFQ81a1bt9q2bdtySZLE1qxZE52sXbvWVq9eHV1eZazqlCv51ylf5Tq5e1Ns68+WR\/6qVd0Chpb7e82Qz\/PYrwPeUf6+4t3FnpsojS5g\/EdD\/HgI3Q+QPjo2dAQdm0QEREAEREAERCB+Ao0uYMBPYYKgu4R9dMTH1IqACIjAlAloOREQgREINL6AGYGJpoiACIiACIiACEROQAVM5Aek9ERg4gS0gAi0jECStGzDDd2uCpiGHqy2JQIiIAIiIAJNJqACpsmnW4+9KUsREAERmAqBNJ3KMlpkSgRUwEwJtJYRAREQAREQAREYHwEVMONjqUgiIAIiIAIiIAJTIqACZkqgtYwIiIAIiEAcBM4\/P4486p7FrPNXATPrE9D6IiACIiACIiACQxNQATM0Mk0QAREQARGYPYGVZ\/DIIyuPoQizI6ACZnbstbIIiIAIiIAIiMCIBFTAjAhO00RABNpNQLsXARGYLQEVMLPlr9VFQAREQAREQARGIKACZgRomiICsyegDERABESg3QRUwLT7\/LV7ERABERABEaglARUwtTy22SetDERABESgrgSSpK6ZK++QQLQFzJYtW8I8e+pV\/XoG0IAIiIAIiIAIiEDtCERbwDjJ8gLFR9WKgAiIgAiIgAi0kUD0BUzxUChokKJdfREQAREQARHoRyBN+422ZKxB24y6gPFChRZx7keOHDH6CLrb1YqACIiACIiACLSDQNQFjBcn3oZHUmYLx6WLgAiIgAhERyCahJIkmlSUyIgEoixg+GZlxP1omgiIgAiIgAiIQAsIRFnAVPl2RUVOC65ObVEExk1A8UQgIJCmQUdq7QhEWcA4RS9SvA3tFDlIccx91IqACIiACIiACDSXQNQFDAUK6GkRdCTU6UtEoCYElKYIiIAIiMCYCERdwJTtUcVLGRXZREAEREAERKBdBKIuYPzHQ7RlwlGpoIFCRZGbCIiACIiACDSEQLQFDIXJIPGipiFnoW2IgAiIgAiIgAhUJDDNAqZiStXdvMCpPkOeIiACIiACbSeQJG0n0Iz9R1\/A8C1LP9SDxvvN1ZgIiIAIiIAIxE9AGZYRiLqACYsT9DLhW5iyjckmAiIgAiIgAiLQXALRFjAUK8XihD7CcXiLLhEBERABEZgcAUUWgRgJRFvAVClQ8KHQiRGschIBERABEYiLQJqeySdJzujS6kkgygKGogRxpK7TIthpEXSJCIhAkwlobyIgAiJwNoEoCxi+WUG8QEEndVqkqNOXiIAIiIAIiMAwBNJ0GG\/5xkYgygLGIXmx4n0KGsT7akVgGgS0hgiIgAiIQHwEoi5gwOVFDG0ojFURCh6kly9jSK9x2UVABERABERABOIjEGUBQ0ERimMLba5T1Ph4scWHcQR92PGi\/2z6WlUEREAEREAERKBIIMoChiQpOhD0ULCFUlaYhP5VdWJW9ZWfCIiACIiACIjAbAkMLGBmm97kV6cAQia\/klYQAREQAREQAREYF4FaFDAUGEjZplf6zQnzkV7xy9aUTQREQAREQAQGENDwhAlEWcBQUPi+0UNx+7TbpaUlczl58qRJxEDXgK4BXQP1ugb8vcG5odM2UfxdRcs+mypRFjAh7Fi+GZmfn7cdO3bksmfPHltcXIxOuFiPHTsWXV5lrOqUK\/nXKV\/lOrl7s1Zssz901eV5MK177Ic\/\/EH+evnBD35gJ048meusPazEfh3s27cvf1fxzuLdlW+0gR\/RFzCxMN+7d68dOHAgl4WFBdu4cWN0smHDBlu\/fn10eZWxqlOu5F+nfJXr5O5Nsa0323PPPS9\/pVx00Xn2tKetslWrVo30vIz9OuAd5e+rXbt25Xtu4keUBQzfurgA3fVeLT5lwo+efA66+2BDx4aOoGPrJVu3brVt27blkiSJrVmzJjpZu3atrV69Orq8yljVKVfyr1O+keRa6TqsU666Dib7zJvGtUDBwjOes3zOc1ahVrpO8Q9lGrmG6w2r847y9xXvrnyjDfyIsoChmHCBuetlLeP9xOeEPti8j454X60IiIAIiEAzCaRpM\/fV1l1FWcD0Ogy+KUF6jcsuAqcJSBEBERABEWg0gdoUMBQufFOChCdS7Idj0kVABERABESgF4E07TUiex0IRF\/AeIHibR2gmpnSFAEREAEREAERmCCBqAsYvnVh77Qu9BH6tBIREAEREAEREIGmEKi+j6gLGN8G3764ULgg9H1crQiIgAiIgAiIQLsIRFnAUKAgxaPARuGCoBfH1RcBERABERCBlRDQ3PoQiLKAoUBBQowULKENHVvoI10EREAEREAERKAdBKIsYMrQU7AU7dhUxBSpqC8CIlBfAspcBESgKoGoCxgKlEEbqeIzKIbGRUAEREAEREAE6kUg2gKGb1aqSr2QK1sRiJeAMhOBNhBIkjbssvl7jLaAAT3friC9dB9jXCICIiACIiACItAeAlEXMO05Bu20S0CfIiACIjA5Ao88MrnYijx9Aipgps9cK4qACIiACMyYwPnnzzgBLb9iAlEXMP47MOyyTMfG2LhEcURABERABERABOpBINoCht9vqSr1QK0sRUAEREAEYiOQprFlVMt8ZpJ0tAUMNIrfsBT7+EhEQAREQAREQATaRyDqAiY8DooXvpEJbdJFQAREQAREwISglQSiLGAoVhBOhBYJdfqhMCYRAREQAREQARFoD4EoCxi+aUE4Bm9dp18UxiQiIAIiMCMCWlYERGAGBKIsYIocvGDhW5fimPoiIAIiIAIiIALtI1CLAsaPhUJGRYzTUCsCpwioEQERqEwgSSq7yjFyAlEXMBQsRX5ltqKP+iIgAiIgAiIgAs0mEHUB02z0jdmdNiICIiACtSCQpmfSTJIzurR6ElABU89zU9YiIAIiIAIi0GoC9S9gWn182rwIiIAIiIAItJOACph2nrt2LQIiIAIikBFI0+yjpf\/WfdsqYOp+gspfBERABERABFpIQAVMCw9dWxYBERCB2RNQBiKwMgIqYFbGT7NFQAREQAREQARmQEAFzAyga0kREIHZE1AGIiAC9SagAqbe56fsRUAEREAERKCVBFTAtPLYtenZE1AGIiACIiACKyGgAmYl9DRXBERABERABERgJgRUwMwE++wXVQYiIAIi0EYCSdLGXTdzzypgmnmu2pUIiIAIiIAINJrAjAqYRjPV5kRABERABCInkCSRJ6j0BhJofAGzZcsWQ\/qRGDTeb67GREAEREAE6kEgTeuRZ98sNXiaQKMLGAqTI0eOGIJ+eteB0sseuEgVAREQARFoKIE0bejGWrCtRhcwLTg\/bVEEREAEpklAa4lANARUwERzFEpEBERABERABESgKoFWFzD8+IgfL1WFJT8REIEZE9DyIiACInCKQKsLmFMMKjVLS0vmcvLkSZOIga4BXQO6Bup1DfCw9zNDR7zfpNbfVbTssanS+gKGb2E4XG\/Ry2R+ft527NiRy549e2xxcTE64WI9duxYdHmVsapTruR\/Kl+xHfN1Xyeuug4m+8ybxrVAkfKTn5zM7+OjR4\/mj\/onnvjnvM\/5VpVp5Fo1lzK\/ffv25e8q3lm8u\/KNNvCj1QUMPz5COFdv0ctk7969duDAgVwWFhZs48aN0cmGDRts\/fr10eVVxqpOuZJ\/nfJVrpO7N8W23mxXrVpla9euyZ+R5513nvHPueeel\/e5z6tK7NcB7yh\/X+3atYttNlIaXcBQlPDNCoLuJ0jf9art1q1bbdu2bbkkSWJr1qyZvgxYc+3atbZ69ero8ipjVadcyb9O+SrXyd2bYltvtv68555G6FPUoA8jsV8HvKP8fcW7i302URpdwHBgFC4IusugvvupFQEREIGZE0hTs07HrNMx63TMOh2zTses0zHrdMw6HbNOx6zTMet0zDods07HLE1nnroSEIFJEhimgJlkHootAiIgAiJQRiD7xtfuvNPsppuqC\/7MK4vXcpuwNOcCUAHTnLPUTkRABJpK4MYbh9vZsP7DRW+E93QLmUYgi24TKmCiOxIlJAIiIAIFAgsLZnNzBWOP7tyc2cJCj8F2m9O03ftv2u5VwDTtRLUfERCBZhKo8q1KkpiV+DUTyHh2labjiaMo0yegAmb6zLWiCIiACAxPYG7ObGGh\/7y5ObO5uWOMgmYAABAASURBVP4+GhWBhhBQAdOQg9Q2RCBeAspsbATuuKN3qCTRty+96WikgQRUwDTwULUlERCBBhPoVcRcc41ZkjR449qaCCwnoAJmOQ\/1GkhAWxKBRhFYWDBLkuVbShKzTme5TT0RaDgBFTANP2BtTwREoIEEit\/CFPsN3LK2JAJFAipgikTG3ldAERABERgzgbk5S5O5PGjezs3luj5EoE0EVMC06bS1VxEQgcYQuCm5w1JL7CYb8i+5M\/0DgSThUxI1gQHJqYAZAEjDIiACIhAjAYqXa+0O25\/q25cYz0c5TZ6ACpjJM9YKIiACIjARAgdNxYsN+c\/55y+f8Mgjy\/tBT2rkBFTARH5ASk8EREAEREAEROBsAipgzmYiiwiIgAjMnsCADNL0jEOantGllRNI03K7rPUloAKmvmenzEVABERABESgtQRUwLT26LVxEehLQIMiIAIiEDUBFTBRH4+SEwEREAEREAERKCOgAqaMimyzJ6AMREAEKhNI08quchSBxhBQAdOYo9RGREAE2kQgTdu0W+1VBM4moALmbCZYJCIgAiIQPYEk6aaYpt1WnyLQJgIqYNp02tqrCIiACIjAaQJJclqVMjYC0wukAmZ6rLWSCIiACIyVQJKMNZyCiUCtCKiAqdVxKVkREAERMEtTUehFYJA9SQZ5aLwuBFTA1OWklKcIiIAIiMDYCaTp2EMq4JQIqICZEmgtIwIi0AYC091jkkx3vTqvlqZ1zl65lxFQAVNGRTYREAERiJhAmnaTO\/\/8bpum3VafItAmAipg2nTa2mvjCWiDIiACItAWAipg2nLS2qcIiEDjCCRJ47akDYlAZQIqYCqjkuNgAvIQARGYBoE0ncYqzV8jSczStPn7bOoOVcA09WS1LxEQgcYTSJLGb1EbFIGeBBpVwPTcpQZEQAREoMEEHnmkwZsb89aSZMwBFW5mBFTAzAy9FhYBERABEZglgSSZ5epRrV3LZFTA1PLYlLQIiIAIiMAwBNK03DtNy+2yxk9ABUz8Z6QMRUAERGAZgTTtdpPELEm6eq0\/lbwIjEBABcwI0DRFBERABERABERgtgQaX8Bs2bLFkF6YGUN6jcsuAiLQeAK132Ca1n4L2oAIDE2g0QUMhcmRI0cMQS\/SwcYYgl4cV18EREAEREAERCBOAo0uYOJErqxEoEBAXREYkUCSjDhR00SgAQRaXcDwzUsDzlBbEAERaBmB8O99SZKWbX6F202SMwH8f4Z5xiKtTgRaXcDU6aAmmKtCi4AI1JxAmtZ8A1NIP02nsIiWmCoBFTAZbn7\/ZdC3MUtLS+Zy8uRJk4iBrgFdA7O6BrLHlm3a1OWPPqs86rQunJAwZ\/rI3\/99l2U4Vmfd31W07K+pMvsCZsZkqxQvpDg\/P287duzIZc+ePba4uBidcLEeO3YsurzKWNUpV\/KvU77KdXL3ZixsH3roSR5L+b1+4sQZnWvVJZZcPZ9B7aTzfeKJf86ZHT16NOdGPmU27INk0rkOWn\/Q+L59+\/J3Fe8s3l35xhv40eoCpmrxwrnv3bvXDhw4kMvCwoJt3LgxOtmwYYOtX78+urzKWNUpV\/KvU77KdXL3Zixsn\/a0VbZq1ar8Xg91rlWXWHL1fAa1k8736U9\/Bo\/yZc\/IMtugPBmfdK6sUUV6+fCO8vfVrl278n038aPRBQw\/FqJIQdD9AOmHOn3EbWXt1q1bbdu2bbkkSWJr1qyJTtauXWurV6+OLq8yVnXKlfzrlK9yndy9GQtbiheeU1ybz3nOKktTO+u+jyVXcqwik843ZOb5lNl8rF876Vz7rV1ljHeUv694d3GtNFEaXcBwYBQuCLqL92lD8XG1ItAYAmlq1umYdTpmnY5Zp2PW6Zh1OmadjlmnY9bpmHU6Zp2OWadj1umYpWljEGgjkyJQ\/7jZn0Xrv4kW76DxBUyLz1ZbFwEzntB33ml2003VBX\/miZ8INJBA2aWdpg3caAu2pAKmBYesLbacwI03DgdgWP\/hoo\/Nu+2Byl7EbWfSb\/\/h353Tz09j9SGgAqY+Z6VMRWA0AgsLZnNz1ebOzZktLFTzldfMCKTpmaX9L2NL0zM2adUIJEnXL027rT7rRUAFTL3OS9lGQ6BmiVT5ViVJzKr41WzrSlcERKCZBFTANPNctSsRWE5gbs5sYWG5rdibmzObmyta1RcBERCBKAmogInyWAYnJQ8RGJrAHXf0npIk+valNx2NiIAIREhABUyEh6KURGBiBHoVMddcY5YkE1tWgcdLIE3NkqQbM0m6rT4HE0iS5T5JsryvXr0IjFjA1GuTylYEROAUgYUFsyQ51TnVJIlZp3Oqo6auBNK0rplPJ+807b1OmvYe00i8BFTAxHs2ykwEJkOg8C1MemOfHy1NJgNFHQMB\/6+PxhCqtSGSZAZb15JjI6ACZmwoFUgEakJgbs7SZC5P9qDNGWL6pzYE0rQ2qdYmUf0dMbU5qmWJqoBZhkMdEWgHgWvtDkstsZvsRv1fA6ze\/yRJN\/807bYDPjVcQmBxcdEOHz5cMiJTzARUwMR8OspNBCZEgOJl\/9wddtC638SY\/qkNgTTtppok3VafKyOQJGb33LPZrrpq3coCafbUCaiAmTpyLSgCsyeQpmZft27xMtWvz03\/iEBcBF7wgsfzhL73PRUwOYgafaiAqdFhKVURGAeBNO1GefnLu60+RaAtBJLk7J2uW3emcHnooeNnO8gSLQEVMNEejRKbAAGFFIHGEEiS7laSpNvqczQC73rX4\/bf\/lu3cHnggXNGC6JZMyGgAmYm2LWoCMyOQJp2104SsyTp6vqsP4E0rf8eJrmDNC2P\/qIXrbPduw\/lgydOdAuZvKOP6AmogJnmEWktEYiIQJJElIxSqUwgTSu7yrEigauv3l7RU24xEVABE9NpKBcRmAKB8E+ZSWK2f\/8UFtUSIlADAmlagyRbmmLZtlXAlFGRTQQaTCD8OX+SNHijLdlaknQ3GhamXYs+qxJIkq5nmnZbfdaDgAqYepyTshSBsRN4yUuOm\/919Gk69vAKOGUCjz2mX0DthzxNzZKkn0e\/MY3FSEAFTIynopxEYIIE9Pe+TBDuFEKnaXeRJOm2fCYJn5KVEEgSs29\/W0XgShhOe64KmGkT13oiEAmBc87RwzqSoxiYRhWHNK3i1W4f\/8axjAL\/KfXx4\/qvkMrYxGpTARPrySgvEZgCgSSZwiJaYiIEkmQiYRsZNE0Hb+v5zz\/H+DGcipjBrGLxUAETy0koDxGYIoEkWb5Ymi7vL++pFxOBsh8BJklMGdY7F4qYeu+gPdmrgGnPWWunIpATSNO8yT+SJG8sTbutPuMnkKZmSXJ2nml6tk2W6gT4pXa805RPSR0IqICpwym1PEdtf3IEkmRysRV5egSSxCxNp7deE1dau1a\/E1a3c1UBU7cTU74iMEYCSdINlqbdVp8i0GQCSTJ4d2k62EcecRBQATPwHOQgAs0hwC8o\/u3fHj\/rRxBlv1fRnF03aydpapYk5XvifMtH2m1N08H7T5Kuz9e\/3m31GT8BFTDxn5EyFIGxEtAvKY4VZxTBXv7ybho62y6HUT79d2BGmas5PQhM2KwCZsKAFV4EYiLg37QkSUxZKZeqBNLULE3NkqR8RpqW29tu9f\/NQpL0JsHfi5QkZvoWqzej2EZUwMR2IspHBCZI4Pvf7\/6iYvgXeiWJHtoTRD6R0OH5TWSBZgQ9vQv\/\/39t2DD4L6rTt1insUWvqICJ\/oiUoAiMj8BDD3Uf4Fu3dluP\/NBDJ1xVGzGBXt8kJEk36TTttvosJzDovzRKErM0LZ8ra3wEVMDEdybKSAQmRiBNu6GTpNvyOTdn9v3vr0WVjJPABGL5N2gTCN3okI8\/\/ni+vyTJm54f\/O8E0tTsoVOFfk9HDURBQAVMFMegJERgOgQOHuyu8\/M\/3\/1RUrdn+V+hroe204i3XVpazJNLkrzRR0UC3\/52tQJ9bq4b8Etfely\/C9NFEfWnCpioj0fJTYpAmjb+9z7OQnf33cft298+56xfAPX\/+uKWW5YXNWcFmIJBv0DZH\/KXv7yu1CFJumbOuKvp0wmkqZVe9z4etpdf3v2m5otfPMfuv\/9+++pXD5t\/exP6SY+DgAqYOM4hz4IbBnnwwQft8OHD+Q10zz33GP0\/+ZMH7fOfX7RvfnPR0BcXF\/NxdAS\/o0eP2k9+8pM8ls8P4zHAC4IxBJ04t9\/+oL3lLYt5fPwZ+9CHDufroiPYyQOd9gtfuD9fn5vb43CzM0aOH\/vY4\/k48fHBTosvY3\/1V39lTzzxBCnlf9Ihru+Dvfh6zEPoEwthvtto3\/\/+44aNGOyD3+\/Axh6IRdxPfepwzhQfZM+eRXv3ux\/P9\/id7zxu+CLhvliT+az5d3\/3d\/boo4\/avfceyffFPvjGgjjs95JLLI9Bn5xYk18YpM84LTbWJi4x8aOPoGOHEflgY57bGSMX7Pv3mxEPXx9nDGGf+\/ebwZY1EObg941vLOW8X\/nK7p\/i8072wUObr86\/8pXjRs6cI2tnQ+YcWd9jffSj9xuciIvAAl\/WwA8bQp8cEWKSmzNm\/JOfPJ5dyz9mai7wvPXW7pmwPtc7LPbvN2Nt9kd8F+bzwmaMeNhZkz89Y6PPHNanpY9wDlwv7M1zx58Y7Atf+OKLTkzm0B45ciRn6zGZgx0\/\/NFpXTwufTbJem5DR2BDLuwZP2Lig46wR4\/70EMnjLPyopOYSJLwyY8+TuTPCLj97u\/+m6Vpan\/913+dX+esxT4QzoE9hOuwB9bBhqDDAxb4kwvcyI\/4tB4DnXFa4qMTz\/vsEV\/ieSzOl9isg\/BMeOyxx4znGLvBn\/sZH55R5EQ8hL3QMg87vqzJNUZLHzty6NCDhDOu81zp87F58+Z89HvfW2fz89vt0ksvyO819uJrsXdyhS3Xg+dBy55o8aVFyIE+go7Ag4Wy48mfJ+SMcE0zjtBnHy74S5YTaH0Bs2XLFkOWY5lN76Hs564HD5rxJ+FOx+zgwe6fHOhfeeUL7U1v2mydjhn6TTeZ3XDDJvud31mX9z\/60Qvs13\/9J\/bOd661u+46atxkjB88aPaXf\/l4bufltGfPkj3veRfk\/bvuut+uvdZs9+4X2mc+szlf94tfXJuvQTxu3quuWmcXX7zJXvrS7s1Mf+fOzfnN\/fa3X2DclMQ5dOhQns9FF70wn3\/99eR1oWHnBlxaWjIeLj\/7s2bXZ2PMveaan7G9e\/9v9pI8YcR929susF\/7tW4u5M6cO+80Iyb+73\/\/iazIWsrnkxs+7G3\/\/m5MXlzsg28ZDh40Yw\/0YcR81nDBzp9mWYMXB74ID60rr7wwf2gxj1g8hPA7fPj\/5Q801uXh8qu\/+ni2581GYXDwoGUMN+V9+HBG\/NcM\/Emu0+GsNufn5Czhzrl2Opa\/cO6++4TBngfYL\/7iOqO9+OLN1o11YX7O5EwuvORvuGFzztPH4XbixAn7xCfW2TvD5aS8AAAQAElEQVTescbuvfc\/7K1vXZWzJRbM2R9X9mte0\/1TJjrCfz66YcOJ\/MdI5Izvr\/zKOmN\/5Mi8G7JrjbMk1oc+tD0\/\/1tuWXv6OuI6YO2DB7v7IU+YwYkXGjE5A2LBmOv0ne88x97whg3Gi+DrX\/+6\/eZvLuX8OG\/W53rnOofVZZedY6961Suz8U1GHIT5XBNf+9rh\/BrlvLguOGPs+DCHnP\/0T9flfNkH1xn5sDdY8jLkOiInckNuyPhyHZAvZ0OfvPbsWWV\/\/udP5kUB\/0l6p2M5c9hz\/7I+eRw8aPk9Q3yuL3LhZcy9wn7ICTa3337I9u\/v3vOc9w0Z507HjHlXZtch\/Ve\/+pz8uuP64Lw4K9qiUNTw4iUO1xB7fMMbtub3Czrrsfcbsr2xLwoDOJEv9zfX153Z\/cbaCLqzwJ98iEPuvKgvzp4Lr3\/98TxXbOyfe5Brn5iw73TMWBMu+BLPY3G+5MI5sBbz7733P\/N4\/CGE\/MgJn927X2gw7nTMOh3LnnH3538gIR\/2wN5YE87shTy4XhljfVgRk3aQ+P3BvYDvbbe9ML\/eyZFr7dWvXpuf7ac\/\/ez8OdvpdM8PBuyJ6w9fcuDsyYH9c\/3AFaEPD3IiZ\/bO+XJNc32wDjb2xf3D\/UQukuUEWl3AULhQQSPoy9FMv8eNwsvhC1+4IPsT7gXZn+i350Lfs7nnns25yo2NjmCgxY\/2Pe9ZlxUlFxo68YiLzg3Jw8P9P\/jB7bkPfYSHH77EoY8\/Ntqwj40+LQ+k6657pb3mNZfnX9NiZy1a5mHnRUceCDbGmItg48WHzhgt6xPjuuteYeTj\/tjxp49v1+eV+YsXm4+hU3jQMgc\/dGK70CfGbbddaB\/5yAV0T0vX\/sLTZ0BxgN912T5xIgYcPa6vyzwfp0X45Vj3o+8+2MgNIS4x2CsPa\/zQaVmLOfgh+BGTMXQfp4U1LWPXX\/+L+dkyh1ishx1Zt24dzWmh\/6IXnbERgzU5F3diPgyI5Ta\/Bsmflzx9fLiursvOzoU+MX0ebdh\/xSsuMYqBxx4783sKrI8fRSat+5MHOuJ24uPPXmmxo7sPTMkbYb774MfYtm0nssJoc84Lm4\/T4u+cGSMue+T8WZc++2av9JmDDR\/8WRM7ueBHn5i03DvExh9fhDH6jBOLPnZ0bMRZu\/YMJ8Zcnv\/8c1w93TKPGAgFBX1i4EA81kLo02ILBbsLc9H5RWJ86BMXHbkuuz9838TClxY\/dHxpEbeh4+Pz4YHO\/UvLuAvPEXwRX4uY9FmX1n25dq\/LrkFsvtamTd1np\/v0at\/3vuP2ghcsL\/KJQT7XZXtEZy6xd+++MH9OoDOOHb7o7AV\/xnwOdgQ\/\/nCDHX\/8DhzoPoew4eM2dK4V5kiWE2hqAbN8lzXopakZF\/I4UuUGQDxWr7ihj\/sO21aJwYO7Vw791qsSu9\/8KmM8AAetQ+74eTz8w77by1p8y+yj2shlJTH58dHLXnb2g9z\/Jtd+efXbMw9r5pJbmTAWCj5hn5d8v\/ihb1EvxiqOD+rDFBnk5+OsR660oa3YD8dcD9cJ\/X28SpskZnxrVsV3Ej68kHvFHXVPveKFdp4jYZ8z8H6oY4NzmEvZj93wKxPuj7CgL\/NxW7iG20ZtPRa5I8SBNXqS0JMUCaiAKRKZUf\/EiePGy6Xf8oPGw7ncsGG\/nz6Mbxin17xe9nBuUfevbYt27xPzIx+5P\/\/5v9vKWvzK7FVsK5lbFp94SNnYOGwem5Y\/MdIOitvplHu87nXHs2\/tur8rUO4xWas\/vPutUtxf2A\/1shiDxsvmVLH1ioudMymLwRjiY+iI9\/u1+L3kJSf6uYw8RmyfjI54f5SW\/Rdj0B90rw9ai7juwzORmN4fV3vzzYv5\/cBaVeOTS3F9n+utjxPX9UEtc6+7bvnvrQ2as7Lx+sxWAVPxrPh5\/iTlGc\/4kX3wg4fzIoYLlrRoP\/OZe+zqqw\/nwjj6Lbf87\/wrTm4CfPANhRtp9+5D2Y9Gui985uC3e\/eDywoAbIx95jP3LluXWIyF8ZmLL4KdNZh3\/fV\/Ztxc+DMPWbXqUdu58948Z\/ywMc7cv\/iLe\/Lc6ROTdtWqJeNrW3R8XfBHx87P\/Z\/97Iezn0V3GV100aF8fz7u7e5s31\/+8p\/m+2FtciUOOi1+2IiJTssYLb+cylwEX2zeoiPMZR7CPFqEMRf6yEUXfTf7EeDhfL\/0mYvgx9zd2Xlgp08bCn6sjQ0dHxfsXBfw95bijj6+xGYe8V1nLsxWZWdTdh3\/6Ec\/soWFp+S5Moc1aJlHLBfiu96rZQ75MI5OyzzioWOjj8469NFDwcbeaBHm7s7OdnfGDHu3vTfPl\/Hd2RixEMbxJwdaxm+77VB+PaJzzeK3O4vla\/70Tz9szGM8zA0bvvgxhn7ppd\/K7yP85ucPn74OGXNxO+tjYy2EPmOIxyQ3zo618CFv5jB+220P5i9S5rE+fr\/0Sw9b2Rnuzhgwh7zwd8EW3qNuZw1fE524f\/AHh+3tb\/+WffObj2Y\/vj2Ur818xncHvIiBnZy8xQcdwc4+yJeWuczhHqM4YBxhDi1zENfZAzrCXGIwjj9x0Bl75SuXshwP0c0FGwotwlxi7dx5n3GNl3Ers+H7utedyM+W+R7TW2KTB+LjnCl9fFx8jDyx+byXvvTh\/Bqiz\/OGPBlnPnOws1da4m7d+mTpmZflXrQRt6miAmbAyW7atMm2bt2avTjnbceOHROVffv22WWX\/bHxgOXBws3+ne\/8H\/vhD99l5513uzH+cz\/3OUvTg\/av\/\/pie+KJ19rGjfP2gQ\/8gV2aPVSRD3\/4hjwGL\/vjx7+Sj\/3yL38rezjfa7xQr7zy9ky\/J19j794\/the\/+M\/sj\/7oj2z9+vflNtblYcEc8njzmz9n27d\/Kp+LDf+LL\/4Ne97zfsseeOCB7Kb6vP3bv70v43M4vyEZf8lL\/sy+8Y23GLni97znfdT+\/d8\/nffZA\/PJ4+lP\/1K+L9qbb77O3va2j+bCuqzJ\/Kuuuj63XXvtZ+3uu+\/O4\/Iw2p09rL\/73Y\/nOZ9\/\/n2G3y\/8wrvsvvtutIcffjjPmRisRU74w\/CyjC+x\/MHKWthgwcudy4F18CUf9ky7Y8dv2JUZOx4wvOx27+bFcsgoJi\/KiiniIMS5887PEsb+5V++a9\/61m\/nOWKDq\/uwJvvemRV6MN68eUc+h1jkjZA348xxIT7XA9cF5\/aP\/3gwn8dZ0MeP2OR5\/Pjd+bVw7rm35zm86U33ZufU+zp+7Wtfe5ob7Mnh8sv\/OH\/xX50V0TxYyY\/rjX2zDvnhd+WVt+VFK3au2+PZtbdmzbfspS\/9VH4Nwnxn9hKBAUyZszPb+3nZdc0a6KuyQpZzRGDOHtkPsjObyzXNdfS1r+3LryfO+eLsWiQfxohLPOZx3ZHDi1\/8FYPvxz72q\/n1h++hQ7fbf\/3XjXkM1uL6edWrFm3Pnrdm19F7sxciZ\/ugEY9YtDuzXNkX+uHD8\/ZTP\/Xf7VnPuto4Q9bmfBlDiO0vrJ1Z3rDk3vuZn7kvY3RfPod9XJRdN2vXPpAVC5\/PX66shQ\/xmAODz33uLbk\/vNjHxz\/+8Z5nyPn9QnYPPPWp1+X3M\/c0z4SdWe7\/9E\/X5fcs+cLmsuw+4Pr68Y+\/mxX7S8aeHnzwtfZbv\/XL9tWvztull16a50U+5MGeXCce89nzjuy+uPXW\/2V+Xb75zZ\/NrzXWIFfuJc6B\/e\/MWNx112\/bW97yljyXZzzjS\/nzh\/PdvftB4\/y5FsiL\/V6Z3W8ILInBtQWXv\/mb9xnXNGNLS5+3T3\/6jfnZPi97zpArfuSDsN8rrrgtf04N8\/yG5Rvf+EZ797vfnT+jdmYMiUeuXC+sszPbDxz+8z9vzM+I63J39lwifziwH64\/\/JEPZM9pnjv4\/PjHt2fvkt\/Ihfv2eHav7s4YEI81WIs4zIH7pdl5DJN\/6Ds\/P5+\/w3iX5Q+LBn08tUF7mchWOPS9e\/fagQMHJi67du3KXiDb7eKLN9vzn\/9TubzpTW+ym2++2WgZv+yyy3KdfL74xVvs93\/\/A3bFFRfmv5nf6Vj2wrosj3HBBRcs05\/5zGcatmuvvSSPy3\/lQX\/79u22K1sX8XWvuuqZ9o53nJP7X5HFvvXW\/5Hr7k8uCLnsOjX39a9\/MnvgPWof\/\/g6e\/\/7t+WsGMdv\/\/5LsuJja54P\/tjIg3EfY4\/0sZMba9J\/z3uuyud5np\/4xCdO50Is\/gsD1sTvIx95W84KX+YirEWf\/aN\/+MObcj70L7nkKTlrxtkbgh0\/hPnYaIl\/bcaOffJfF9DiC7Pf+70TeRx0\/JH77\/+WsQdypI\/gT4uwJnHhfEXGmLPkv2YiFvNYCx\/G8Sc2gg4r8tuVsScGcWnpM868PXseNY9x991b8\/ywc930E+YQy+UDH9iePcR\/ZDfd9BT71Kcezq+LK7J8yQWW5Ee+nDk6dq5d5t93n+XXAv6sTW6XXPKUPMb111+Vt+zjrW+9INfZP5wR5jNGPIS5CLZd2b5piektYwh9F2JckeWKcN3QZw78dp2KwVp33bU2Xx8uzCV\/ztfj0bI37Oj4IcQhJrZQiM2ZINjdh7W9zzqcNWujY6cNfa7NrjfPmxhXZHthTdbuJfv2\/c\/8mbAr2x8CO3Jn3i23vNq+9rVn588P1nEhT9YpxvR8yINY+KMTD52c4Xf55Zfn9yRrcJbcv6xFnxjkji+CjbUY\/\/znn5vfi+QIb86f+dzPrONCfsTAj5YYXNOME5+8icWzhHH8PD\/6CPnjN4qwR\/ZM\/uyN\/IhJn3VgDlfWIFfG2Qf7uSI7M86YFmEc2ZWdD3ERdPYCA+IRF0F3GSXvcA7vMGvgPypgKhwqRcy2bdusLfLc5z53pL2OOm8lXGex5kry7Tf3ZS\/bNBL3fjFXOuZ8vV1pPJ8\/7nged+Vte+7zcbGK8SxjzGlcvEeJwzvMGvhPqwsY\/8+nt2zZYugNPF9tSQREQAREQAQaSaDVBQwnSuGCoEtEYNYEtL4IiIAIiEA1Aq0vYKphkpcIiIAIiIAIiEBMBFTAFE6DHyeFEg67PbTNWu+VUy97\/3wnO+o5eRuuVmYLx2eh98qpl30WOYZr9sqrlz2cOy2dXIprYUOq2ot+k+qX5cRaZXZsCOOzkrL1sSHFnLAhRfu0+mVrY0OKOWBDivZp9nutX2bHhkwzv3Ct4tr0Qyn6Mhba6qSrgCk5LX6k5OLDHLLb0N0+y5Y8ynLqZZ9lrqztudLSd4kx31459bL7XmbV9sqrl30WeZJLcV1sXA8Iuo+jY0PQ3T6ttteaZXZs5ImgTyvHcJ2ydbGRE4Lu\/ujYEHS3T6stWxMb+SDongs6NgTd7dNse61bZsdGrgj6NPNkrV5rko8Lfgi+bkPHVjeJqoCpG7yY8uVCjCkf5SICRQJ1ukZ75drLXtzrtPux5lXGoU65kn+d8q1TrrBdqaiAKSFINYqUDEVnIk8kusT6y87MuAAAA89JREFUJES+bbvR+uDQkAhMhECd7rE65TqRw1p50L4ReOYifZ1qOKgCpuTQuJmQOhw4eSJ1yLUEdbQmZwpX9GgTVWIi0BAC3GtIHe63uuTplwZMEfJ2WxNaFTCFU+SQCyZ1W0iAG51rAUGPHYHnWYdcY2fZtPy4Jrg+JrqvMQQnR4R8xxBOIU4RgOkptXGNCpjCkermKQAZcxe+Tb6hxoxrqHBwRYaaJOdGE6jL\/UaedTsIz9nbWPOPPb+VcFMBsxJ6misCkRBo8kOqAmK5lBDgmlBBWwJmDCa4IoTyFl0yXQIqYAq8uRi58RF0H0bHhqC7fZYteZAPgu65oGND0N0ea0uO5Iqgx5AneZAPgu45oWND0N0+65ZcyAlB93zQsSHobo+lJSdyQ9A9L3RsCLrbY2zJjzwR9JhyJCcXz4sc3Ybu9lm25FGWUy\/7LHPtt3aM+fbKqZe93\/5iG1MBU3IiHCxSHMKGFO2z7JMPUswBG1K0z7rfKyfsyKzzC9cnHyS0oWND0HOJ5IOckGI62JCifRb9sjywIcV8sCFF+7T6vdYus2NDppVb2TrF9emHEs5xe2ibps76xfWwIVXtRb9J9svyYr0yOzaE8VlI2drYkGI+2JCivS59FTB1OSnlKQIiIAIiIAIicJqACpjTKGqrKHEREAEREAERaB0BFTCtO3JtWAREQAREQATqT2DlBUz9GWgHIiACkRHgFzojS0npiIAIREZABUxkB6J0RKDtBChe6vyLhW0\/P+2\/OgF5royACpiV8dNsERABERABERCBGRBQATMD6FpSBESgnIC+fSnnMhmroopAvQmogKn3+Sl7EYiWAMUIydEi6Ag6gj5I8CvKoDkaFwERaAcBFTDtOGftUgRmQoDig99nQdARdAQ9TIo+9tBG3wU7Oq1EBERABFTA6BoQARGYGIFiwVHsV124rLipOld+IiACzSSgAqaZ56pdDSQgh5gI9CtQ+o3FtAflIgIiMF0CKmCmy1uriYAIDEFAxcsQsOQqAi0joAJmRgeuZUVABLoEBhUpjIfSnaVPERCBthNQAdP2K0D7F4EJESj+vkuvftEepsNYUcJx6SIgAq0jcHrDKmBOo5AiAiIgAiIgAiJQFwIqYOpyUspTBERABERg9gSUQTQEVMBEcxRKRAREQAREQAREoCoBFTBVSclPBERABGZPQBmIgAicIqAC5hQINSIgAiIgAiIgAvUhoAKmPmelTEVg9gSUgQiIgAhEQkAFTCQHoTREQAREQAREQASqE1ABU52VPGdPQBmIgAiIgAiIQE7g\/wMAAP\/\/hGUx0AAAAAZJREFUAwC45Ju\/CSSIqwAAAABJRU5ErkJggg==","height":337,"width":560}}
%---
%[output:6282d1b9]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]  --- A08 | セクション 4: 精密質量データベース検索  [Analytics L3] ---\n","truncated":false}}
%---
%[output:4e34cb05]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]  未知物質 1（高分解能 [M+H]+ = 136.1122、中性 = 135.1049 Da）:\n","truncated":false}}
%---
%[output:12375154]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    低分解能 (+-0.50 Da): 1 候補\n","truncated":false}}
%---
%[output:53f9a152]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    高分解能 (5.0 ppm): 1 候補\n","truncated":false}}
%---
%[output:3a37cea0]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]  未知物質 2（高分解能 [M+H]+ = 331.0150、中性 = 330.0077 Da）:\n","truncated":false}}
%---
%[output:3b285c81]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    低分解能 (+-0.50 Da): 1 候補\n","truncated":false}}
%---
%[output:7755c8a5]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    高分解能 (5.0 ppm): 1 候補\n","truncated":false}}
%---
%[output:96065190]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]  未知物質 3（高分解能 [M+H]+ = 286.1441、中性 = 285.1369 Da）:\n","truncated":false}}
%---
%[output:898cafa8]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    低分解能 (+-0.50 Da): 2 候補\n","truncated":false}}
%---
%[output:03dfc9fd]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    高分解能 (5.0 ppm): 1 候補\n","truncated":false}}
%---
%[output:8035a326]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]  未知物質 4（高分解能 [M+H]+ = 288.1742、中性 = 287.1669 Da）:\n","truncated":false}}
%---
%[output:7f864fa0]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    低分解能 (+-0.50 Da): 1 候補\n","truncated":false}}
%---
%[output:17fa0efc]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    高分解能 (5.0 ppm): 1 候補\n","truncated":false}}
%---
%[output:9549627e]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]  未知物質 5（高分解能 [M+H]+ = 195.0878、中性 = 194.0805 Da）:\n","truncated":false}}
%---
%[output:54a3c245]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    低分解能 (+-0.50 Da): 2 候補\n","truncated":false}}
%---
%[output:942abfe4]
%   data: {"dataType":"text","outputData":{"text":"[07:35:36][INFO]    高分解能 (5.0 ppm): 1 候補\n","truncated":false}}
%---
%[output:4c8f82fc]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeydsWsty5Wvm8uAJJgZFEjIAg+IE4ydGfwCKTAKHL3MPIwDy4MtnBsFw\/XkRtGI8fsHhHm+gYL3J0w8ibETM5mDk0i8IzMzTGIu14Pgjb59vI7r9undu3t39+7q7s\/c361Vq1atqvqqtXtZukfnk\/\/v\/yQgAQlIQAISkMDECHxS+D8JSEACEpCABFoSMHxsAhYwY9+A60tAAhKQgAQk0JqABUxrZE6QgAQkMD4BdyCBpROwgFn6E+D5JSABCUhAAhMkYAEzwUtzyxIYn4A7kIAEJDAuAQuYcfm7ugQkIAEJSEACWxCwgNkCmlPGJ+AOJCABCUhg2QQsYJZ9\/55eAhKQgAQkMEkCFjBbXZuTJCABCUhAAhIYk4AFzJj0XXs0Am\/evFm79rqxNv6ILbcsGr6yTR+l4\/RD6\/wxvq6NebRlrZuDn1jaVFW+GI+xaMt++uvGUn\/ZTvvk6EvkbaqqNZlb9lf5IibGoi376a8bS\/1lO+2TQ0kgawI9bs4CpkeYppoGAT7w375923izxCMmpC02Cj82ol\/OX+4Ts04RS65UxJf7+OpEfOQjDhuFTVul8ryIYS5j0Y8WH2PRb9KW59CPediInCj8fbbkDZE3bNqqPr5Q7C360TKXsehHi4+x6Ddpy3PoxzxsRE4U\/rRlPO2X7XQcu6xyvH0J5EbAAia3G3E\/OyPABzaL0aZKfdi8IEL0UfRpq\/qRj7HUpr9OxJXHyB9iLGxa+kOIfdTlZ4yYWDtsWoQ\/bYlPfalNHIoYxhB9hL0rsY9Q3ZrE1O2NMWIiR9i0CH\/aEp\/6Ups4FDGMIfoIu07MrRpP\/djkKgt\/1dyJ+9z+jAhYwMzoMj3KZgJVH8p8cDOTtiz8IeYyTh87VNXHR2yI\/iYRS840jj5KfWV73fg6f3l+2mcO+0h9VTYxxDKGXdWmPmKJQ+HHDoWPtizmln1992MfaVu1Bnshpmos9RFDLD7sqjb1EUscCj92KHy0ZTG37LMvgSUQsIBZwi17xg8EeCF86JQMXgSp0mH80Q+bXAg\/LcIOERcK36a2nIM+Ks8jb\/iqxhmr8jMPMU6bCl\/MSf1VdhqLjYhL27JNPxXxZTHOHlI\/vioRk\/rTPnYojUntGG\/Sxjz2hr1pDjERi42YU7wa0b6aRWrTT8VYWYyTN\/XjW6eITceZiz982PhQ+Gjx0yoJ5ErAAibXm3FfOyPABzcf1ohFaRE2ivEqm7Hwh00fkSNEfxuRM7TN\/PKc2A8tY7Qh+qHw0eKjDdGvEuP4o8VG7D\/asOkjYkP0ETHhixZ\/U5Xn0183N\/LXtVVz03jGy318ZRGDL1psFPujRfhCxIbCR0z4oo2xbdvIQ260bR7nSWCXBCxgdknbtbIkwIc3H9qIDdKG6DNOi7AZC5t+2aaPiAvRbyrmRCz5EX1axhA2vpbaeTj7RCxMi7BDnCUUvrStG0vjUps1mBc++mGva4kva11sn372hshJi7BD6Z7Cl7Yxnvq62KyPyNslj3MlsAsCFjC7oOwa2RPgQxuxUdoQ\/bIYw8eHPCrb9BFxIfrbiPxom7lVc8iFqsaqfMRyhqqxso9YfNGGHX1ahD9E7lD4aIlDVWOMI8aIwaalj42w8SH6TcScUJN4YsjPHOxNIpaYaMOOPi3CHyJ3KHy0xKGqMcZTEUMsPlr62CF8YUdLTJU\/xm0lkAMBC5gcbmEpe8j8nHxgt\/ngJhZxLFqEvUl1cbGHyEFsKPURF\/3UDl+5jZg0F3b4y\/Hb9MkXivlpP7VjnPVD4aOtisXfROQjLnJEH1+diAvVxW07FvuhjRzYiD4twg7FfmjDR0scwlYSWCqBxRcwfDCgpT4ASz53+gLgGYg+Lf0x2bA++0j3ED7a1F+OS8fCJgZFv9yWczKOr24OMahpHLFlkT9UHos++cMut8xlnDbGsPGF6MfYupaYstbFhp\/8zIn+urZpXNV88oeqxvGRn7ZO5CCOthyHj7Gy8Jdj7UsgJwJLKmA+4s4XLF+kCPujAB2LIMDd8wykh6WPP\/VtstfFN\/UTx7rldfCjGIu2HLepT45UxJMLH3aIPmIsfLT4UNnPWCpi0n4TO51DfvqhTfOJL8fgC5XH2vTZQzkeHyJ\/OoYPlf1pDDYxtG2UziE\/\/dC6PMSlY3V9xspK52pLIEcCiy5gcrwQ9zQ8AT6o01XK\/Rgr+9N+lY0PMT\/asNM+PoQPYaM6Ox0rx9Jfp3QedqqYE751\/Sb+iKEt5wsfbSrioo+Nyn18KPx9tk3yEoPSdemj1IeND2GnKvvoo7oYxtIYbIQfYafCpyQwHIE8My+6gOEDIM9rcVcSkIAEJCABCdQRWHQBUwfGMQlIQAISyIOAu5BAFQELmFcq\/Cy57rsxT09PhZKBz4DPgM+Az8AUn4HX19ws\/1l8AdOkePn000+Ly8tLJQOfgUU+A37t+\/k37Wfg+9\/\/\/ur\/hM+till0AbOpeOGyqbZ\/9atfFXd3d8XDw0O2urm5YbvZ7zNnhuv2JtuHIhh8\/s0fF3\/41k8764uvf2f1vH73u99dtbl\/fa17NnL3x70tmW8wWOqzy\/l5h62+0Gb2r0UXMNwlRUyI\/jqdn58XFxcX2Yr9sXfanPc5xb3BdEy2OTALBi9HXyv6Ekw5Gy35sVW\/nzFwXTrfYNDXc0semPKs0pIfO1exP\/Y5Ry26gOG\/e0k1xwv2TBKQgAQkIIE5Elh0ATOnC\/3KV75S\/PCHPyxo+z2X2WAq22Geg5OTE5\/bYdCusvrsrjAM8i+f3UGwtkpqAdMKV77BfFD96Ec\/yneDE96ZbIe7PNkOx5bM8oXCMJLtMFzbZM2+gGlzGGMlIAEJSEACElgGAQuYZdyzp5SABCQggWURmP1pLWBmf8UeUAISkIAEJDA\/AhYw87tTTyQBCUhgfALuQAIDE7CAGRiw6SUggWUT4JdhjqXn5+cCjbV+DuvG0\/fJ5\/9RfPL5v3dW5IMrGuuMsY8ltxYwS759zy6B+RLI4mS83Mb8q0i+\/e1vFz\/4wQ8K2qX+dQBXV1erZ+Ev\/+Ufi7\/+53\/oLPKQkF+tMCbbuf71ALBtKguYpqSMk4AEJNCSAAUMv8Z96r\/Kn2OX\/9oEfKjsp5\/6U5uxEH5En7Ys\/CHGwqYt9\/GtU5vYdTnG9Fftf85\/PQDnbSoLmKakjJNAGwLGSiAhwK9z51fNf\/WrXy1yFnssi+9g8BvLaVPhQ+V4+hydFqU2fUQe5sZY2LQo\/Gls2LSMkwPRXyfGybduvM7P3FA5LvzRpuPho039YeNPFf51LfsnPh3neYLB0mUBs\/QnwPNLQAI7IcB3Y8b8cVKTHyF963\/+ry\/9rcX8PXEpHF6mKPWVbeakMdj4quLwMYaIiz5tKsZR6iMelf0Rg5\/x6NPio90k4pgbol+eE2O0MUYc\/RD9GEvbGKddF1OObxKXzlmCbQEzz1v2VBKQQGYEKGD4cdLn3\/xx8Ydv\/TQ7ffH17xT\/73e\/\/RI1XrCpg5cowkeLsEP0y3MYw8cYdir89GnTcfr460Q8qosZcoy1Udc1OGuaBxt1zbuE+RYwS7hlzygBCWRDgL\/NOFdtgsTLFhFHi7ARL136tFVijLhUxFX1y37moojFThX+dS35EOO0KLXph\/A3UazPvCbxTWLINUTeJmtPMWaYAmaKJNyzBCQgAQlsTYAXL5NpUdmmX1bEpS9uYsKPjRhH2GidzViVyIcYo0WpTT+Ef5OI3RSzzTh5ORvaZv7S5ljALO3GPa8EJCCBLQnEizVetFum+TCtnC\/60UYg66Ho0xKDyn7Ghhbr9rUGueIM2Nior\/xzzmMBM+fb9WwSkIAEeiLASxVFOmxeuNFPW\/yMp76yzTgKPzaiHy02Ih\/CDhGDyv50vDxGfIzXtcQxN0Q\/4vHRp0XYMYaNL0Q\/xtI2xmnTGGx8qBzPWOrTLgoLGJ8CCUhAAhL4E4H1DS\/VVESWX6oxHv5ynzmpGE\/762zyoXScuSj1lW3mbIopz4k+c0Pho8UXbdj0Q\/hC4UvbGIs2HcMOPy199h82ffVnAosoYHgA\/nzkL1uMoS977UlAAhIYhsAnPf1K+096+LX4aY51p42XJ22qqvgYj7FyP\/VjV43jYyyU9sOmTRWxVS1xVf6p+Ka+\/yE5z76AqStOGOPhQNhDgja3BCSwmcCcI\/gFdvwCMn4VfR+\/0r7vHOyL\/bHPOd+DZ5sPgdkXMBQn87kuTyIBCUyVAIVB7n+lAPubKl\/3vTwCsy9glnelnnh7As6UwPAEKGRyVh2Bpt+pTuNSO82NH+GjLQt\/iLGwact9fOvUJnZdjjb+Xa\/XZm9zi110AcN3Z3jYEPbcLtfzSEAC+RDgN\/Hm\/lcJlP+GYz4bU0Ez7WPjayvmpZ+5YdOiNF8aix1j2Cj6VS3j5KNNVRXbly\/W6yufedYTWHQBwwPNw4aw12MqVn8\/CB9A6OXlpRhC5pRrrs9A3ddGl7Fcz9vXvlI2fHbwVwl8evZvxT\/97bvs9MPT\/yzYX5H8j89GhIs2lPaxU\/FZSlz4sPFFP9rw0SLiGMOmTYUPpT7iUdkfMfgZjz52KHxDtazD+kPlj7zrnlOetVDEzrFddAHT5kL520DjL0O7vb0tHh8fsxIP6\/Pzc1Z7yo3RtvuR7WPBs9Xm66VpLHnRtneT+zzOVmbxjb\/6oshV5b2mfV7IodSf2ozz8k592PgYw06Fnz5tOk4ff52IR3Ux6RixKPWlNmOh8EeftsqHPxTju2zfvXtX+Zl\/f39fxPuKd9cu97TLtZICZpfLTm8t\/uO2h4eHAl1fXxenp6dZ6eTkpDg+Ps5qT7kx2nY\/sj0tDg8PB\/miPTo6mvVzOxS3QS6jJikFRVnlcF7kxNBWibGqOamPefSjxUbMRdgIOxW+TYr4cu50XlVMnY+5VeP4d6F1n\/m8o3hXoZubm11sZZQ1FlnAxAPMg4eNsOtugD9eeHFxUaCzs7Nif38\/Kx0cHBR7e3tZ7Sk3RtvuR7bvn\/W6r49tx7iTuT+327LJYR6fjZsU+4zPUFqEnxZhVynGWAMbERctNmIcYaN1NmNVKueriunkG2kyXz9V4h3Fuwrx7hppe4Mvu4gCpvzwpn1sNDhpF5CABCQwQQLx+Ugb4hjYtF0UhQi5sBH5osVGjCPsEDGo7I\/xtCUu7WvPg8AiCph5XJWnkIAEJFBJYCdOioDQpgWJ21RYMI4iFzaiHy02Ih\/CDhGDyv50PMYijj52xJRbxlEaQx+lvvK8cr9tfHm+\/WYELGCacTJKAhKQQC8Efv\/Hvyie\/ys\/1R2Ol3dZVfG8uBGxjGOj6ONLxVjaX2czH6XjzEWpr2wzJ2KwUTkm7TOO6nzpeJXNeqk\/zaXdLwELmH55mk0CyyPgiRsR4JfX8d8j\/P3vTou\/+9e\/yU7s63+8+UrBPuNAm17E5XH6KJ2f9lM\/NmMIO1TXjzHaVDG3qiWuyj+Ub9frDXWOKeS1gJnCLblHCUhg8gQo\/QhoWQAAEABJREFUDNI\/zcifEMlN\/\/v\/\/N\/Jc972AFWFR5Vv2\/zO65+ABUz\/TM24WwKuJoHsCfC7hBAbpZDJVeyPfaqnL\/3y0tx4cE+qKCxgfAokIAEJDESAQoUfG\/HLxOIXi9lefvgla7LYjgXPE88Vz9dAj+4k0lrAdL0m50tAAhJYQ4AXzJg\/NvrFL35R\/PznPy8+++yz1S\/hzO1HVrvYT\/wit8+\/+ePiD9\/6aWd98fXvrG77Zz\/72ahsea5WG1nwvyxgFnz5Hl0CEhieAEUMv1BsLH3jG99Y\/QLOsdYfe12+U8Etvxx9rehL5ONcY7LluWIfU1bXvVvAdCXofAlIQAISkIAEdk7AAmbnyF1QAhKQgATGJ+AOpk7AAmbqN+j+JSABCUhAAgskYAGzwEv3yBKQwPgE3IEEJNCNgAVMN37OloAEJCABCUhgBAIWMCNAd0kJjE\/AHUhAAhKYNgELmGnfn7uXgAQkIAEJLJKABcwir338Q7sDCUhAAhKQQBcCFjBd6DlXAhKQgAQkIIFRCCy0gBmFtYtKQAISkIAEJNATgUUUMG\/evFmLizG0NsABCUhAAhKQgATeE8jo37MvYOqKE8bevn1bIOyM7sWtSEACEpCABCRQQ2D2BQzFSc35Pww1jfswQUMCEpCABHZNwPUk8IHA7AuYDyddY\/CdF7RmWLcEJCABCUhAAhkSWHwBw3dekEVMhk+nW5JAbgTcjwQkkA2BxRcwTW\/i6empCL28vBRKBkt6Bpp+nbSNWxJDzzrOZ0bbZ7JpfM73Ge8q2qbnmWKcBUzDW7u6uiouLy9Xur29LR4fH7MSD+rz83NWe8qN0bb7yYjtaPfLs9XwS6VVGHnRtnfjvPrPIZ\/dx4Lnq9VD2TCYvCjHZ\/D+\/n71ruKdxbur4ZEmF2YB0\/DK7u7uioeHh5Wur6+L09PTrHRyclIcHx9ntafcGG27H9meFoeHhw2\/UtqFHR0d+dwO+Fnis7vMZ5d3VLyvbm5u2n1RTih6kQVM\/Pcu8d++0Meuu7fz8\/Pi4uJipbOzs2J\/fz8rHRwcFHt7e8PuKbMz7+oOZPv+Wa\/7+th2jDv0uX3PFxZ9y2f3Pdttn8+6edxVrs8u76h4X\/HuqjvHlMcWUcCUi5O0j42mfInuXQISkIAEJLA0AlMqYJZ2N55XAhKQgAQkIIE1BCxg1oDRLQEJSEACEpgHgXmewgJmnvfqqSQgAQlIQAKzJmABM+vr9XASkIAExifgDiQwBAELmCGomlMCEpCABCQggUEJWMAMitfkEpDA+ATcgQQkMEcCFjBzvFXPJAEJSEACEpg5AQuYmV+wxxufgDuQgAQkIIH+CVjA9M\/UjBKQgAQkIAEJDEzAAmZgwOOndwcSkIAEJCCB+RGwgJnfnXoiCUhAAhKQwOwJDF7AzJ6gB5SABCQgAQlIYOcELGB2jtwFJSABCUhAAhsJGLCBgAXMBkAOS0ACEpCABCSQHwELmPzuxB1JQAISGJ+AO5BA5gQsYDK\/ILcnAQlIQAISkMDHBCxgPmaiRwISGJ+AO5CABCRQS2ARBcybN29qIWwar53soAQkIAEJSEACOycw+wJmU3GyaXznN+KCeRBwFxKQgAQkkDWB2Rcwb9++zfoC3JwEJCABCUhAAu0JzL6AaY8kixluQgISkIAEJCCBGgKLLmD48ZHfoal5OhySgAQkIAEJZEqguoDJdLNjbuvp6akIvby8FEoGS3oGhvraWxJDzzrOZ8YSn914V9EOdf4c8i6+gOG7MFxEtNhVurq6Ki4vL1e6vb0tHh8fsxIP6vPzc1Z7yo3RtvuR7WPBs1X1ddHVR1607d04r\/5zyGd3989uDs\/k\/f396l3FO4t3V9ev01znL7qA4cdHiMuJFrtKd3d3xcPDw0rX19fF6elpVjo5OSmOj4+z2lNujLbdj2xPi8PDw6ovi86+o6Mjn9sBP0t8dpf57PKOivfVzc1N56\/TXBMssoDZ9N2Wqss6Pz8vLi4uVjo7Oyv29\/ez0sHBQbG3t5fVnnJjtO1+ZPv+Wa\/6uujq4058bt\/zhUV3fTmXz+57Hl2f06r53FWuzy7vqHhf8e6q2v8cfIsoYMrfXdnUn8PFegYJSEACEpDAnAlkXcA0+U5Jk5g5X6Bnk0BOBNyLBCQggV0RyLqAAQIFSip8Ifzl76bEmK0EJCABCUhAAvMlkH0BQ4GSiqIlhH++V+PJ2hNwhgQkIAEJLIVA9gVM+SIsWspE7EtAAhKQgASWRyDLAia+w5JeR\/hoKWIQdhoztu36EpCABCQgAQnshkCWBQzFSYgiBUWfNtBgMxZ9WwlIQAISkIAEJkdgqw1nWcCkJ6FIQVGoRBsxjIVtKwEJSEACEpDAMghkWcBEkZK2aaGCH3FF0WIrCUhAAhKQQGsCTpgkgSwLmHKxkvahTB9RvNDiUxKQgAQkIAEJLIdAlgUMhQmKa8BG0beVgAQkMCMCHkUCEtiCQJYFDN9VQXEebBRFDC1KfRFrKwEJSEACEpDA\/AlkWcBQnAT6tEjBxk+LsJUEJNCRgNMlIAEJTJBAlgVMFCflFr7hw0blPj4lAQlIQAISkMC8CWRZwATy+E4MbZ0i3naSBNy0BCQgAQlIoDWBLAsYipXySeI7LWkbdjnWvgQkIAEJSEAC8yaQZQHTpjBpE1t5lTolIAEJSEACEpgcgSwLGL4Dg6BZ1zKGiFMSkIAEJCABCeyOwNgrZVnA8F0VBJy6ljFEnJKABCQgAQlIYDkEsixg+sZf910axlDfa5pPAhKQgASGJGDupROYTAETRUbaYqO6S6wbZ4zv4CDsujyOSUACEpCABCSQD4GsCxgKC1BVtfhCxKwTMevG9EtAAhLYloDzJCCBcQlkXcDwXREEIgoRbFr6fajPXH3sxxwSkIAEJCABCTQjkGUBQ6GCOAJFBjaiT1sWfiWBZRHwtBKQgASWTSDLAoaiBcXVhE1bpYjbtqUgIm\/d\/KenpyL08vJSKBks6Rmo+9roMrYkhp51nM+MLs9n3dyc7zPeVbR1Z5j6WJYFTBVUCgwKjaqxLj5ykntTjqurq+Ly8nKl29vb4vHxMSvxoD4\/P+9sT7mdf8j9yPax4Nna9DWyzTh50ZD3t+TcPrvLfHbv7+9X7yreWby7tvnanMKcrAuYcmFR7ncF3LR4YZ27u7vi4eFhpevr6+L09DQrnZycFMfHx1ntKTdG2+5HtqfF4eEhXwa96+joyOd2wM8Sn91lPru8o+J9dXNz0\/vXbS4Jsy5ggESRQRt6349eUZT7fx5Zb6VzsEPrZxTF+fl5cXFxsdLZ2Vmxv7+flQ4ODoq9vb2s9pQbo233I9v3z3rd18e2Y9yJz+17vrDoWz6779lu+3zWzeOucn12eUfF+4p3V905pjyWfQETcCkywo4WX5PvypRjok+bKvLaSkACEpCABGZJYEaHyrKAoTAJrWPNOMXHunH9EpCABCQgAQnMl0CWBQy4KU4QdoiiBZu2PIZfSUACEpBA1gTcnAR6I5BtAVN1wihaaCliqmL0SUACEpCABCQwfwKTKGCqihWLmPk\/nJ5QAr0TMKEEJDAbAlkWMBQnKWH6iEKGNsaw8UXfVgISkIAEJCCBZRDIsoBJ0VOkRD+163wxZiuBzAi4HQlIQAIS6IlA9gUM32FZp54YmEYCEpCABCQggYkRyLKAiYIFlnzXZZ0YVy0IGCoBCUhAAhKYCYEsC5goWKKQ2dTO5C48hgQkIAEJSEACDQnssoBpuKU\/h0UhgyfsqpZxJQEJSEACEpDAcghkXcDENVC0hG0rAQlIQAISWBYBT1tFYBIFTNXG8cWPlrCVBCQgAQlIQALLITDZAobihe\/MoOVclyeVgAQksHsCriiBHAlkXcBQpKQKgPgsXIKGrQQkIAEJSGB5BLIuYLgOCpUQhQuiz5iSgASWQMAzSkACEviYQPYFTLplChdEEZP6tSUgAQlIQAISWBaBSRUwcTUWMUHCdhcEXEMCEpCABPIjMMkCBox9FjF+RweiSgISkIAEJDAdApMtYEDcRxGTf\/HCSZUEJCABCUhAAimBrAsYCpR0s0PYu1hjiH2bUwISkIAEJLBkAhsLmNzhWIDkfkPuTwISkIAEJNA\/gckUMP6op\/\/LN6MEJCABCQxGwMQDE5hMATMwh43pn56eitDLy0uxrSJHX23VPvrKHXmq1sjVF3vuq606Z1+5I0\/VGrn5Nn6BbBlQPmcw6ast58+139d5I0\/VOWOsr7ZqjRx9Wz6aG6eVz9oX18hTzt+mHzloNx5kwgEWMA0v7+rqqri8vFzp9va2eHx8bK1f\/\/rXxU9+8pNVjsjVtf3e975XkJcH9fn5ufjNb34z2BrbnHmXc+AwBF+YwpazDLUGecmfqzh\/wy+VVmHkRZwbBkPcH3nJn6vY3yDnfv288XPhseD5avVQNgwmL+K5GvIOyd9W9\/f3H94zvLsaHmlyYRYwDa\/s7u6ueHh4WOn6+ro4PT1trT\/+8Y\/Fb3\/72+Lzb\/64+MO3ftpZX3z9O6t8x8fHxcnJSUH7xRdfrHyfnv1b8U9\/+66zfnj6n6t85N7mzLucMxTfo6OjFVvOEmssje\/h4WExxP9ke1rEM+XnQvvPVL4mN2mJzy7vqHhf3dzcDPGlm0VOC5iG13B+fl5cXFysdHZ2Vuzv728llns5+lrRl8jHXg4ODoq9vb3VnvB946++KPoS+VhjCmKvfbElD\/k4d7DFxtcXW\/KQj7y5i322UKNQzizb\/RUrnre+RELY+rnw\/nMaHn0Lvrk+u7yj4n3Fu6vvs+eSzwLm9Sb8k0yvEPxHAhKQgAQkMCECFjATuiy32oKAoRKQgAQkMGsCFjCzvl4PJwEJSEACEpgngUkUMPwOmIn9mGeeT4unkoAEJCABCWRCYBIFjMVLJk+L25CABCQgAQkMSqB58kkUMM2PY6QEJCABCUhAAksgkG0Bw4+NQusugvF1Y\/olIAEJSEACbQkYPx0C2RYw\/NgoVIWT4oXxqjF9EpCABCQgAQnMm0C2BQwFSii9gvBZvKRUtCUggXkQ8BQSkEBTAtkWMBQoIQ6TFi748SkJSEACEpCABJZJINsCJq7DwiVI2EpgeAKuIAEJSGAqBLIuYChe+G4LmgpQ9ykBCUhAAhKQwPAEsi5ghj++K+RFwN1IQAISkIAEmhHIuoDhOy98FwY1O45REpCABCQgAQksgUDWBQwXQBGDKGIQvqFkXglIQAISkIAEpkEg+wImMFLEIIoYFH5bCUhAAhKQgARGJTDK4pMpYIIORQyKvq0EJCABCUhAAssjMLkCZnlX5IklIAEJSKCWgIOLJJB1AcOPisqKW8Iftq0EJCABCUhAAssikHUBw1Xw46JUFC4IH+ObRCxaF8cYWjeuXwISkMAGAg5LQAIjEMi+gEmZUGhQuCDsdKzKJoZYhF2OwccYwi6P25eABCQgAQlIIE8CkylgKDAoNAIjNr7o20pgsQQ8uAQkIJcyBoEAABAASURBVIEFEsiygKEwQdxHtBQs9FPhi\/HUry0BCUhAAhKQwLwJZFnAUJikokhBfV8Fa5AXYfedfyH5PKYEJCABCUhg5wSyLGDKFCguEIVG1VjZ17RPPvIi7Lp5T09PRejl5aXYRnX5u4yle+mSp25uukaudt3+u4yl5+2Sp25uukaOdt3eu4ylZ+2Sp25uukaOdt3eu4ylZ+2Sp25uukaudt3+u4yl5+2Sp25uukYbO95VtHX5pz42iQImIFNohP2h3ZFxdXVVXF5ernR7e1s8Pj621vPz8yC7fffu3aq4Ij8aYhHW2ObMu5wz1NnJizgL7RL5DnVu8iLZ9v9U8TXLCwy+qP8VioI1uLucNdTZyYs4O21OfO\/v71fvKt5ZvLuG2FsOOSdTwGz6DsnQMO\/u7oqHh4eVrq+vi9PT09Y6PDwcZJvHx8fFyclJQTvkGtuceZdzhjr70dHRii1nGWoN7o78uWqoc8v2tBiKLc+UnwvD8c352eUdFe+rm5ubte+dqQ9MpoDZBjTfsaHwQdiRgz42PmyEjW+dzs\/Pi4uLi5XOzs6K\/f39rbQufxc\/ezk4OCj29vZWe+qSa91c1piC1u2\/i59zB1vsLrnWzSVv7lq39y5+zizb\/S4I186FrZ8L7z+n10LqMADfXJ9d3lHxvuLd1eGYWU+ddQEDeQoThB1K+9goxmwlIAEJSGAXBFxDAt0IzL6A6YbH2RKQgAQkIAEJ5EjAAibHW3FPEpDA4ARcQAISmDYBC5hp35+7l4AEJCABCSySgAXMIq\/dQ49PwB1IQAISkEAXAhYwXeg5VwISkIAEJCCBUQhMooBp8secR6E34UXdugQkIAEJSGDKBCZRwPjHnKf8iLl3CUhAAhKQQP8ERipg+j+IGSUgAQlIQAISWA6BLAsYfmQUWs5VeFIJSEACEpDABgIOfyCQZQHDj4xCsVMKmrBtJSABCUhAAhJYNoEsCxiKldCyr8fTS0ACEsiKgJuRQDYEsixg+O4LhKLFVhKQgAQkIAEJSCAIZFnAxOZsJSABCXyJgB0JSEACfyIwqQImfqwU7Z\/OYCMBCUhAAhKQwMIITKqA4UdKqShkFnZfHndcAq4uAQlIQAKZEJhUAVNmRjFjEVOmYl8CEpCABCQwfwKTLmDmfz2lE9qVgAQkIAEJSGBFINsChu+urHa44V+b4vgODVqXhjG0bly\/BCQgAQlIQAL5EWhTwIy6+02FStXmKEyYh7DLMfgYQ9jlcfsSkIAEJCABCeRJYDIFzND4KGKGXsP8EpCABCSwRAKeeQgCiy9g+M4LGgKuOSUgAQlIQAISGIbA4gsYvvOCLGKGecDMKgEJjE\/AHUhgjgQWX8A0vdSnp6ci9PLyUmyjpmu1jUv30nZu0\/h0jVztpmdpG5eet+3cpvHpGjnaTc\/RNi49a9u5TePTNXK0m56jbVx61rZzm8ana+RqNz1L27j0vG3nNo1P12hjx7uKtulaU4yzgGl4a1dXV8Xl5eVKt7e3xePjY2s9Pz83XK1d2Lt371bFFflRu9nNolljmzPvcs5QZycv4iy0zYi1i8qdb7dzr2dBXiTb9Yy2HeGZ4gUGX7Rtnrp5rMHd5ayhzk5exNlp6zhtO7Yt3\/v7+9W7incW765t1899ngVMwxu6u7srHh4eVrq+vi5OT09b6\/DwsOFq7cKOj4+Lk5OTgnbINbY58y7nDHX2o6OjFVvOMtQa3B35c9VQ55btaTEUW54pPxeG45vzs8s7Kt5XNzc37V4oE4qedQET\/20L\/30LdtwLfWx82Agb3zqdn58XFxcXK52dnRX7+\/tbaV3+Ln72cnBwUOzt7a321CXXurmsMQVV7b+rj3MHW+yu+armkzd3Ve27q48zy3a\/K8bK+bD1c+H953QloI5O+Ob67PKOivcV766OR812+qwLGKhTmCDsUNrHRjFmKwEJSEACEpBA\/gRmX8CMfwXuQAISkIAEJCCBvglYwPRN1HwSkIAEJCABCXQnsCGDBcwGQA5LQAISkIAEJJAfAQuY\/O7EHUlAAhKQwPgE3EHmBCxgMr8gtycBCUhAAhKQwMcELGA+ZqJHAhKQwPgE3IEEJFBLwAKmFo+DEpCABCQgAQnkSMACJsdbcU8SGJ+AO5CABCSQNQELmKyvx81JQAISkIAEJFBFwAKmioq+8Qm4AwlIQAISkEANAQuYGjgOSUACEpCABCSQJwELmOp70SsBCUhAAhKQQMYELGAyvhy3JgEJSEACEpgWgd3t1gJmd6xdSQISkIAEJCCBnghYwPQE0jQSkIAEJDA+AXewHAIWMMu5a08qAQlIQAISmA0BC5jZXKUHkYAExifgDiQggV0RsIDZFWnXkYAEJCABCUigNwKzL2DevHlToDpim8br5jomgZwIuBcJSEACSyEw6wKGwuTt27cFwq661HX+qlh9EpCABCQgAQnkQWDWBUweiJe0C88qAQlIQAIS2A0BC5jdcHYVCUhAAhKQgAR6JDCrAqYtF358xI+X2s4zXgISkIAEJCCBcQksuoBpg\/7p6akIvby8FNuozXptYtO9tJnXJjZdI1e7zXnaxKbnbTOvTWy6Ro52m7O0iU3P2mZem9h0jRztNmdpE5uetc28NrHpGrnabc7TJjY9b5t5bWLTNdrY8a6ibbjeJMMWX8DwXRhuLlrsKl1dXRWXl5cr3d7eFo+Pj631\/Pxclbqz7927d6viivyoc8KKBKyxzZl3OWeos5MXcRbaCjydXbnzHerc5EWy7fwIfZSAZ4oXGHzRRwE9OFiDu8tZQ52dvIiz0\/aA86MU2\/K9v79fvat4Z\/Hu+ijxTByLLmD48RHiLqPFrtLd3V3x8PCw0vX1dXF6etpah4eHVak7+46Pj4uTk5OCdsg1tjnzLucMdfajo6MVW84y1BrcHflz1VDnlu1pMRRbnqnJfC5s8Xna9GtlKL45P7u8o+J9dXNz0\/kdk2uCWRcwFCV8ZwVhxyXQD7tpe35+XlxcXKx0dnZW7O\/vb6Wm67WJYy8HBwfF3t7eak9t5jaNZY0pqOl52sRx7mCL3WZu01jy5q6mZ2kTx5llu98GWeNY2Pq58P5zujG0FoHwzfXZ5R0V7yveXS2ONanQWRcw3ASFC8IObepHnK0EJLAIAh5SAhKYIIHZFzATvBO3LAEJSEACEpDABgIWMBsAOSyBwQm4gAQkIAEJtCZgAdMamRMkIAEJSEACEhibgAXM2Dcw\/vruQAISkIAEJDA5AhYwk7syNywBCUhAAhKQwPgFjHcgAQlIQAISkIAEWhKwgGkJzHAJSEACEpBADgSWvgcLmKU\/AZ5fAhKQgAQkMEECFjATvDS3LAEJSGB8Au5AAuMSsIAZl7+rS0ACEpCABCSwBQELmC2gOUUCEhifgDuQgASWTcACZtn37+klIAEJSEACkyRgATPJa3PT4xNwBxKQgAQkMCYBC5gx6bu2BCQgAQlIQAJbEbCA2Qrb+JPcgQQkIAEJSGDJBCxglnz7nl0CEpCABCQwUQJbFjATPa3bloAEJCABCUhgFgRmX8C8efOmQOtuizG0bly\/BCQgAQlIoDcCJuqNwKwLGAqTt2\/fFgi7TA0fYwi7PG5fAhKQgAQkIIE8Ccy6gMkTubuSgAQkMBoBF5bAbAgsuoDhOy+zuUkPIgEJSEACElgQgUUXMAu6Z48qgTwIuAsJSEACPRGwgHkFyX\/\/sum7MU9PT0Xo5eWl2EavSw3yT7qXQRZ4TZqukav9us1B\/knPO8gCr0nTNXK0X7c4yD\/pWQdZ4DVpukaO9usWB\/knPesgC7wmTdfI1X7d5iD\/pOcdZIHXpOkabex4V9G+ppntP4svYJoUL9z+1dVVcXl5udLt7W3x+PjYWs\/Pz6TqXe\/evVsVV+RHvS\/wmpA1tjnzLuc0OPvrSdr\/Q17EWWjbZ9g8I3e+Q52bvEi2m5+RthE8U7zA4Ivazm8SzxrcXc4a6uzkRZydtgmvtjHb8r2\/v1+9q3hn8e5qu+5U4hddwDQtXrjMu7u74uHhYaXr6+vi9PS0tQ4PD0nVu46Pj4uTk5OCdsg1tjnzLucMdfajo6MVW84y1BrcHflz1VDnlu1pMRRbnik\/F4bjm\/Ozyzsq3lc3Nze9v3NySTjrAoYfC1GkIOyATj+16aPwVbXn5+fFxcXFSmdnZ8X+\/n57vc6pyt3Vx14ODg6Kvb291Z665quazxpTUNXeu\/o4d7DF7pqvaj55c1fVvrv6OLNs97tirJwPWz8X3n9OVwLq6IRvrs8u76h4X\/Hu6njUbKfPuoCBOoULwg5FnzZVjNtKQAISkIAEJJAPgaqdzL6AqTq0PglIQAISkIAEpk3AAmba9+fuJSABCUhgcAIukCMBC5gcb8U9SUACEpCABCRQS8ACphaPgxKQgATGJ+AOJCCBjwlYwHzMRI8EJCABCUhAApkTsIDJ\/ILcngTGJ+AOJCABCeRHwAImvztxRxKQgAQkIAEJbCBgAbMBkMPjE3AHEpCABCQggTIBC5gyEfsSkIAEJCABCWRPwAJm4xUZIAEJSEACEpBAbgQsYHK7EfcjAQlIQAISmAOBgc9gATMwYNNLQAISkIAEJNA\/AQuY\/pmaUQISkIAExifgDmZOwAJm5hfs8SQgAQlIQAJzJGABM8db9UwSkMD4BNyBBCQwKAELmEHxmlwCEpCABCQggSEIWMAMQdWcEhifgDuQgAQkMGsCFjCzvl4PJwEJSEACEpgngcUXMG\/evCnQPK93xFO5tAQkIAEJSGBAAosuYChc3r59WyDsATkPnvr5+bn45S9\/Wfz+978ffK2lLRBsaZd29qHPC1OeW9qh11pifrjC18+F\/m8\/2NL2n92MTQjMtYBpcvZZxfBF9Nlnn83qTLkchg9\/2Q5zG7Idhmtk9XMhSPTf+uz2z7RtRguYtsSMl4AEJCABCcyWwHQOZgHT8K6enp6KroqlPvn8P4pPPv\/3zop87CvsaH\/\/x78onv+ruyIfa+Su2OsnPfONvJw\/7KXxjXPLtvvnAM9RqqHYskbkjnZpz23KYKnPbtz9HFsLmA23+tWvfrU4Pz8vrq6uisvLy04iB8v95b\/8Y\/HX\/\/wPnUUe8pEXYX\/66ac0xd\/\/7rT4u3\/9m84iDwnJ3\/X8Q89nj+wVLn3yDabkR6wBlyXxjXPLtttnQNXXwFBsyYt4XuMZnsJzW8Woiy8YLPXZ5fy8w3iX8SzMSRYwG26TS7+7uyseHh6UDHwGfAZ8BnwGJvcM8A7b8Kqb5LAFTINro4i5uLgolAx8Bub+DHg+n\/H5PQO8wxq86iYXsugCJv74NH+EGntyt+eGJSABCUhAAgslsOgChjuncEHYSgJjE3B9CUhAAhJoRmDxBUwzTEZJQAISkIAEJJATAQuYnG6j4174UVi3FM5eRwC2aN24\/u0JwBVtn8GZdQRkW0dn+zG4pto+kzO3JWABsy25zObxhZTZlmazHdjyY0aEPZuDZXAQeMJc9817AAAD9ElEQVQVYWewpVltQabDXifPbWjYlcxeRSCrAqZqg\/qaEeCLqFmkURKQgAQkIIHpE7CAmf4deoKBCVgcDgdYtsOxNfPwBPgOFxp+pY0rLDLAAmaR1+6hJZAPAV4AyGKm3zuRab88q7LxzCJYV43rG5aABcywfM0+IwJ8SPFhNaMjZXEUmCL4ZrEhN9GewAJn8Mwu8NhZHdkCJqvrcDO5EuDl6gdW\/7cD1\/6zmjEIBN9ow2\/bnYBMuzPsmsECpitB58+eAB9UFi9ZX7ObqyDAM4sYihZbSWAuBCxg5nKTnmNQAhQxoUEXWlhyXqzBFXthx\/e4EybA8+qzO+4FWsCMy7\/X1fmC6jWhyVYE4Jpq5Uz\/pd2JQLDtlMTJawnAd+2gA50IwBZ1SuLkrQlYwGyNzokSkIAEJCABCYxFwAJmLPL9rWsmCUhAAhKQwOIIWMAs7so9sAQkIAEJSGD6BLoXMNNn4AkkIIGEAP9hYtKtNJvEVE2smlflq5rbxJfmSu2quZvGq+bok4AE8iFgAZPPXbgTCYxCgBd5KjaR9sPGnyr80TIWdtrib6OY22ZO01hyN401TgJDEzB\/NwIWMN34OVsCkyfAn6JIxYHSftj4EUVA6kttxqNPSx8xB6U2fZT6sJmHYgxflRgvi7jwkYO+koAE5knAAmae9+qpJDAYgW0KA+YgNkWbKvVhh4ihGIl+tOFjfJ0i1raOgGMSmDYBC5hp35+7l0AnAhQDZZGw7It+eSztY\/ctCpS+c1bl43xVfn0SkEC+BCxg8r0bdyaBwQlQIKRKF0z9YTMeNm3ax26jbWIpNGLdbeY7RwISmA8BC5j53KUnkUAnAmlxQJFAv1PCkSazb\/Y\/0vIuKwEJ7IiABcyOQLtMbgTcT0qg6qVPEYA\/jUttxjbFpPHYxNOGIkf069o2sXV5HJOABOZBwAJmHvfoKSSwFQGKAlQuLCIZfsZR+MptxJT9ffZZn3U25ayLWze2zr9pLcclIIFxCVjAjMTfZSWQAwGKAlS3F8ZRGlP30mcslM4p28SU81bF9BlXzm9fAhKYLgELmOnenTuXwCgEqgqKKERoyypvkvmIuPIYfcZCxCD8VWoTV5WH+VX+qrX0SUACWRD4sAkLmA8oNCQgAQhseqFvGidHnZiP1sUwFloXE\/42cTEn2qZzI95WAhLIi4AFTF734W4kIAEJSCBnAu4tGwIWMNlchRuRgAQkIAEJSKApAQuYpqSMk4AEJDA+AXcgAQn8iYAFzJ9A2EhAAhKQgAQkMB0CFjDTuSt3KoHxCbgDCUhAApkQsIDJ5CLchgQkIAEJSEACzQlYwDRnZeT4BNyBBCQgAQlIYEXgvwEAAP\/\/BwGXvQAAAAZJREFUAwD9dLiCvjyjJAAAAABJRU5ErkJggg==","height":337,"width":560}}
%---
%[output:31aabc81]
%   data: {"dataType":"text","outputData":{"text":"[07:35:37][INFO]  --- A08 | セクション 5: 同位体パターンスコアリング  [Analytics L3] ---\n","truncated":false}}
%---
%[output:1d481ae0]
%   data: {"dataType":"text","outputData":{"text":"[07:35:37][INFO]  未知物質 1 -- 同位体スコアでランク付けした高分解能候補:\n","truncated":false}}
%---
%[output:9807d432]
%   data: {"dataType":"text","outputData":{"text":"        Name         Formula     ExactMass    ppmError    IsoScore\n    _____________    ________    _________    ________    ________\n\n    \"AMPHETAMINE\"    \"C9H13N\"      135.1      0.68123     0.99957 \n\n","truncated":false}}
%---
%[output:58c248d8]
%   data: {"dataType":"text","outputData":{"text":"[07:35:37][INFO]  --- A08 | セクション 6: 完全同定ワークフロー  [Analytics L3] ---\n","truncated":false}}
%---
%[output:1b49ab3e]
%   data: {"dataType":"text","outputData":{"text":"[07:35:37][INFO]  === 完全同定ワークフロー ===\n","truncated":false}}
%---
%[output:3f6938ad]
%   data: {"dataType":"text","outputData":{"text":"[07:35:37][INFO]  未知物質 1:  真=AMPHETAMINE  予測=AMPHETAMINE  [ 正解]\n[07:35:37][INFO]  未知物質 2:  真=FUROSEMIDE  予測=FUROSEMIDE  [ 正解]\n[07:35:37][INFO]  未知物質 3:  真=MORPHINE  予測=MORPHINE  [ 正解]\n[07:35:37][INFO]  未知物質 4:  真=CYPROHEPTADINE  予測=CYPROHEPTADINE  [ 正解]\n[07:35:37][INFO]  未知物質 5:  真=CAFFEINE  予測=CAFFEINE  [ 正解]\n","truncated":false}}
%---
%[output:51b8cfd1]
%   data: {"dataType":"text","outputData":{"text":"    Unknown         TrueID            Predicted        ppmError    IsoScore    Correct\n    _______    ________________    ________________    ________    ________    _______\n\n       1       \"AMPHETAMINE\"       \"AMPHETAMINE\"        0.68123    0.99957      true  \n       2       \"FUROSEMIDE\"        \"FUROSEMIDE\"        0.053748    0.99982      true  \n       3       \"MORPHINE\"          \"MORPHINE\"            1.2995    0.99966      true  \n       4       \"CYPROHEPTADINE\"    \"CYPROHEPTADINE\"      1.8051    0.99963      true  \n       5       \"CAFFEINE\"          \"CAFFEINE\"           0.61124    0.99948      true  \n\n","truncated":false}}
%---
%[output:461e74df]
%   data: {"dataType":"text","outputData":{"text":"[07:35:37][INFO]  同定精度: 5 \/ 5 = 100%\n","truncated":false}}
%---
%[output:47827195]
%   data: {"dataType":"text","outputData":{"text":"[07:35:37][INFO]  --- A08 | ローカル関数  [Analytics L3] ---\n","truncated":false}}
%---
