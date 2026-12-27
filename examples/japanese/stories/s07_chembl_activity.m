%[text] # S07: ChEMBL から生物活性データを取得する
%[text] EasyMolKit 応用ストーリー -- レイヤー 2
%[text] ストーリー: あなたは計算創薬ラボの大学院生。指導教員から、公開バイオアクティビティデータベース ChEMBL を使って EGFR（上皮成長因子受容体）の既知阻害剤の全体像を調査するよう依頼された。
%[text] EGFR は非小細胞肺がん（NSCLC）などの固形腫瘍で過剰発現する受容体チロシンキナーゼ。2003 年以降、複数の小分子 EGFR 阻害剤がFDA から承認されている:
%[text] - ゲフィチニブ (Iressa, 2003, 第 1 世代)
%[text] - エルロチニブ (Tarceva, 2004, 第 1 世代)
%[text] - アファチニブ (Gilotrif, 2013, 第 2 世代, 共有結合)
%[text] - オシメルチニブ (Tagrisso, 2015, 第 3 世代, T790M 選択的) \
%[text] **あなたの課題:**
%[text] 1. ChEMBL で EGFR を特定し、ターゲット識別子を確認する。
%[text] 2. EGFR に対する IC50 バイオアクティビティデータを 50 件取得する。
%[text] 3. IC50 分布を調べ、効果量の単位を理解する。
%[text] 4. 高活性阻害剤（IC50 \<= 100 nM）にフィルタする。
%[text] 5. 活性化合物セットを SDF ファイルに保存する。
%[text] 6. エルロチニブに対する類似度スクリーニングを行い活性化合物を順位付ける。
%[text] 7. 上位ヒットを可視化し、別のクエリ化合物と比較する。 \
%[text] 学習目標
%[text] - `emk.db.searchChemblTarget` で ChEMBL のタンパク質ターゲットを検索する
%[text] - `emk.db.getChemblActivity` で IC50 バイオアクティビティデータをダウンロードする
%[text] - 活性単位（nM）と創薬における効果量の閾値を理解する
%[text] - バイオアクティビティデータと構造類似度解析を連携させる
%[text] - `emk.io.writeSdf` でキュレーション済み化合物セットをエクスポートする \
%[text] 前提条件
%[text] - F03（フィンガープリント）と F04（類似度）の完了
%[text] - 推奨: F04 の類似検索（旧 S04 バーチャルスクリーニングは F04 に統合）とS06（PubChem 検索）
%[text] - 追加ツールボックス不要（MATLAB 単独で実行できる）
%[text] - インターネット接続が必要（ChEMBL REST API） \
%[text] **推定所要時間:** 30〜45 分
%[text] データローカルデータファイル不要。化合物はリアルタイムで以下から取得: ChEMBL REST API  https://www.ebi.ac.uk/chembl/api/data/
%[text] 参照文献Mendez D et al. (2019) ChEMBL: towards direct deposition of bioassay data. Nucleic Acids Res 47:D930-D940. doi:10.1093/nar/gky1075
%[text] Paez JG et al. (2004) EGFR mutations in lung cancer: correlation with clinical response to gefitinib therapy. Science 304:1497-1500. doi:10.1126/science.1099314
%[text] Yun CH et al. (2008) The T790M mutation in EGFR kinase causes drug resistance by increasing the affinity for ATP. Proc Natl Acad Sci USA 105:2070-2075. doi:10.1073/pnas.0709662105
%[text] Willett P (2006) Similarity-based virtual screening using 2D fingerprints. Drug Discov Today 11:1046-1053. doi:10.1016/j.drudis.2006.10.005
%[text] 注意このストーリーはライブ ChEMBL REST API にクエリを送信する。インターネット接続が必要。ChEMBL のデータベース更新に伴い結果がわずかに異なる場合がある。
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
logSection("S07", "セクション 0: セットアップ", "Stories L2"); %[output:0803a8c9]
emk.setup.initPython(); %[output:593e9f49]
%[text] メイン実行前に Python/RDKit プロセスをウォームアップする
mol_warmup = emk.mol.fromSmiles("C");   % メタン -- 軽量
clear mol_warmup;
logInfo("S07: セットアップ完了"); %[output:72274c18]
%%
%[text] ## セクション 1: ターゲット -- 腫瘍学の創薬における EGFR
logSection("S07", "セクション 1: ターゲット -- 腫瘍学の創薬における EGFR", "Stories L2"); %[output:4cb518b5]
%[text] **概念:** タンパク質キナーゼターゲットと EGFR の成功事例。EGFR（遺伝子: EGFR、別名 erbB1 または HER1）は膜貫通型受容体チロシンキナーゼ。リガンド（EGF または TGF-alpha）が結合すると、EGFR が二量体化して自己リン酸化し、細胞増殖・生存・遊走のシグナル伝達が起動する。
%[text] EGFR の活性化変異（エクソン 19 欠失・L858R 点変異）はキナーゼを常時活性状態に固定し、NSCLC 患者の約 15% で制御不能な腫瘍増殖を引き起こす（東アジア人・女性・非喫煙者で高頻度）。
%[text] EGFR キナーゼの活性部位は ATP と結合する。小分子阻害剤はATP と競合するか、Cys797 と共有結合を形成する:
%[text] **第 1 世代（可逆的）:** エルロチニブ・ゲフィチニブ-- 野生型 EGFR、エクソン 19 欠失 / L858R 変異に感受性-- T790M「ゲートキーパー」変異で耐性が生じる
%[text] **第 2 世代（不可逆的共有結合）:** アファチニブ・ダコミチニブ-- Cys797 との共有結合; T790M を部分的に克服
%[text] **第 3 世代（T790M 選択的）:** オシメルチニブ
%[text] - T790M 専用設計
%[text] - 変異選択的
%[text] - 現在 EGFR 変異型 NSCLC の第一選択標準治療 \
%[text] **ChEMBL が有用な理由:** ChEMBL（European Bioinformatics Institute, EMBL-EBI）は査読済み学術誌から抽出した生物活性薬物様小分子の手動キュレーションデータベース。2024 年時点で収録されているのは: \>240 万件の化合物\>2000 万件のバイオアクティビティ測定値\>15,000 件のタンパク質ターゲット
%[text] **EGFR（ChEMBL ID:** CHEMBL203）には数千件の IC50 値が公開された生化学アッセイから収録されており、計算解析に最適なデータセット。
%[text] **活性測定値:** IC50 IC50 = ターゲットの活性を 50% 阻害する化合物濃度。IC50 が低いほど強力な阻害。単位: nM（ナノモル）。
%[text] **創薬の目安:**
%[text] - IC50 \<= 100 nM --\> 高活性（ヒット/リード品質）
%[text] - IC50 100〜1000 nM --\> 中程度の活性
%[text] - IC50 \> 1000 nM --\> 弱活性または不活性（1 uM 境界）
%[text] - IC50 \> 10000 nM --\> 不活性（10 uM 閾値も使用される） \
EGFR_NAME   = "EGFR";
ERLOTINIB_SMILES = "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1";
ERLOTINIB_NAME   = "Erlotinib";
logInfo("ストーリーターゲット: %s", EGFR_NAME); %[output:84d77046]
logInfo("参照化合物: %s", ERLOTINIB_NAME); %[output:56430332]
logInfo("  SMILES: %s", ERLOTINIB_SMILES); %[output:48515a7c]
%[text] **読み方:** IC50 は半数阻害濃度で、単位は nM である。IC50 が低いほど、より低い濃度で
%[text] 50% の阻害に達するので、より強力である。
%[text] エルロチニブ（第 1 世代の EGFR 阻害剤）の SMILES には、次の特徴が見える。(a) アルキン基（-C\#C-）: EGFR のバックポケットへの結合に関わるファーマコフォア。(b) キナゾリンコア（窒素 2 個の二環系）: ヒンジ領域に結合する。(c) メトキシエトキシ鎖 2 本（-OCCOC-）: 水溶性と選択性を決める。
%%
%[text] ## セクション 2: ChEMBL で EGFR を検索する
logSection("S07", "セクション 2: ChEMBL で EGFR を検索する", "Stories L2"); %[output:54e56671]
%[text] **概念:** ChEMBL ターゲット識別子。
%[text] ChEMBL のすべてのタンパク質ターゲットには CHEMBL{数字} 形式の安定した一意識別子がある。主要な創薬ターゲット:
%[text] - `CHEMBL203` -- EGFR（ヒト）
%[text] - `CHEMBL230` -- シクロオキシゲナーゼ-2 / COX-2（ヒト）
%[text] - `CHEMBL279` -- VEGFR2 / KDR（ヒト）
%[text] - `CHEMBL3736` -- ACE2 / アンジオテンシン変換酵素 2（ヒト） \
%[text] ChEMBL ターゲットエンドポイントを使って、優先名のサブストリング検索でターゲット ID をプログラムから取得できる。
logInfo("ChEMBL で EGFR ターゲットを検索中..."); %[output:887d7b95]
targetTbl = emk.db.searchChemblTarget( ... %[output:group:6c87a7ec] %[output:9bbc228b]
    "Epidermal growth factor receptor", ... %[output:9bbc228b]
    TargetType="SINGLE PROTEIN", MaxRows=5); %[output:group:6c87a7ec] %[output:9bbc228b]
logInfo("ChEMBL ターゲット検索結果:"); %[output:4e4fbf1b]
disp(targetTbl(:, ["TargetChEMBLID","PreferredName","Organism"])); %[output:3fe8d9db]
%[text] CHEMBL203 がヒト EGFR であることを確認する。
%[text] Organism == "Homo sapiens" の行が目的のターゲット。
humanIdx = find(targetTbl.Organism == "Homo sapiens", 1, "first");
if isempty(humanIdx) %[output:group:0f6af069]
    % フォールバック: 既知の ChEMBL ID を直接使用する。
    logWarn("結果にヒト EGFR が見つからなかった; CHEMBL203 を直接使用");
    EGFR_CHEMBL_ID = "CHEMBL203";
else
    EGFR_CHEMBL_ID = targetTbl.TargetChEMBLID(humanIdx);
    logInfo("EGFR ターゲット確認: %s (%s, %s)", ... %[output:15124ecd]
        EGFR_CHEMBL_ID, ... %[output:15124ecd]
        targetTbl.PreferredName(humanIdx), ... %[output:15124ecd]
        targetTbl.Organism(humanIdx)); %[output:15124ecd]
end %[output:group:0f6af069]
%[text] **読み方:** EGFR の ChEMBL ターゲット ID は CHEMBL203 である。検索結果に複数の EGFR エントリが
%[text] 返るのは、ChEMBL がヒト、マウス、ラットなど複数の生物種のターゲットを収録しているためで、ヒト（Homo sapiens）のエントリが最も多くのバイオアクティビティを持ち、治療上も重要である。
%[text] 別のターゲットも searchChemblTarget で探せる（例: ヒト COX-2 は CHEMBL230）。
%%
%[text] ## セクション 3: EGFR の IC50 バイオアクティビティデータをダウンロードする
logSection("S07", "セクション 3: EGFR の IC50 バイオアクティビティデータをダウンロードする", "Stories L2"); %[output:790007f1]
%[text] **概念:** ChEMBL アクティビティエンドポイント。ChEMBL アクティビティエンドポイントは指定タンパク質ターゲットの測定バイオアクティビティデータを返す。各レコード（アクティビティ）には:
%[text] - テストした化合物（ChEMBL ID + SMILES）
%[text] - アッセイタイプ（生化学的・細胞系など）
%[text] - 測定値: タイプ（IC50・Ki・EC50 等）、値、単位、関係子 \
%[text] **関係子の種類:**
%[text] - `"="` -- 正確な測定値（例: IC50 = 5.2 nM）
%[text] - `"<"` -- 上限（例: IC50 \< 1000 nM、化合物は活性）
%[text] - `">"` -- 下限（例: IC50 \> 10000 nM、化合物は不活性） \
%[text] getChemblActivity は "=" 関係子のみ（正確な測定値）にフィルタし、nM 単位で有効な正規 SMILES を持つ行のみを返す。
%[text] ChEMBL には EGFR の IC50 レコードが \>5,000 件収録されている。この教材では 50 件を取得する。
logInfo("ChEMBL から EGFR IC50 データを取得中（最大 50 件）..."); %[output:1d366233]
actTbl = emk.db.getChemblActivity(EGFR_CHEMBL_ID, ... %[output:group:79796e67] %[output:1a67f39c]
    ActivityType="IC50", MaxRows=50); %[output:group:79796e67] %[output:1a67f39c]
logInfo("活性データセット: %d 化合物の IC50 データ", height(actTbl)); %[output:26acfdf4]
logInfo("カラム: %s", strjoin(actTbl.Properties.VariableNames, ", ")); %[output:3465554b]
logInfo("IC50 統計（nM）:"); %[output:52fa2cc7]
logInfo("  最小値  : %.1f nM", min(actTbl.Value_nM)); %[output:3a8e8d6d]
logInfo("  中央値  : %.1f nM", median(actTbl.Value_nM)); %[output:7be85e6f]
logInfo("  最大値  : %.1f nM", max(actTbl.Value_nM)); %[output:6d6cb72c]
%[text] 最初の数行を表示する
disp(actTbl(1:min(5, height(actTbl)), ... %[output:group:1adebebe] %[output:91678433]
    ["MoleculeChEMBLID","Name","Value_nM"])); %[output:group:1adebebe] %[output:91678433]
%[text] **読み方:** IC50 の代わりに Ki も取得できる（ActivityType="Ki"）。Ki（阻害定数）は結合親和性の
%[text] 熱力学的な指標、IC50 は機能的な指標で、どちらも単位は nM である。
%%
%[text] ## セクション 4: IC50 分布を調べる
logSection("S07", "セクション 4: IC50 分布を調べる", "Stories L2"); %[output:05a75a66]
%[text] **概念:** 効果量分布と対数スケール思考。
%[text] 創薬における IC50 値は何桁にもわたって分布する:
%[text] - サブ nM (\<1 nM) -- 超強力（抗体・共有結合阻害剤）
%[text] - 1〜10 nM -- 非常に強力（リード最適化済み薬物）
%[text] - 10〜100 nM -- 強力（リード品質）
%[text] - 100〜1000 nM -- 中程度（ヒット品質）
%[text] - \>1000 nM (\>1 uM) -- 弱活性（出発点のみ）
%[text] - \>10000 nM (\>10 uM) -- 不活性 \
%[text] **呼び名の約束:** この教材では、上の 3 つ（IC50 \<= 100 nM）をまとめて「高活性」と呼び、セクション 1・4 の集計とセクション 5 の絞り込みに使う。細かく分ける必要があるときだけ、上の 6 段の呼び名を使う。
%[text] 範囲が非常に広いため、医薬化学者は -log10(IC50) 空間（pIC50）で作業する: pIC50 = -log10(IC50 モル濃度) = -log10(IC50\_nM \* 1e-9) = 9 - log10(IC50\_nM)
%[text] **pIC50 が高いほど強力:**
%[text] - pIC50 \> 7 (IC50 \< 100 nM) -- 高活性（この教材の絞り込み基準）
%[text] - pIC50 \> 8 (IC50 \< 10 nM) -- 非常に強力
%[text] - pIC50 \> 9 (IC50 \< 1 nM) -- 超強力 \
%[text] pIC50 を計算する
pIC50 = 9 - log10(actTbl.Value_nM);
actTbl.pIC50 = pIC50;
logInfo("pIC50 統計:"); %[output:09536347]
logInfo("  最小値  : %.2f (IC50 = %.1f nM)", min(pIC50), max(actTbl.Value_nM)); %[output:1ef4fce1]
logInfo("  中央値  : %.2f (IC50 = %.1f nM)", median(pIC50), median(actTbl.Value_nM)); %[output:31f7b7d0]
logInfo("  最大値  : %.2f (IC50 = %.1f nM)", max(pIC50), min(actTbl.Value_nM)); %[output:1308204e]
%[text] 効果量クラス別の化合物数
nHigh    = sum(actTbl.Value_nM <= 100);
nMod     = sum(actTbl.Value_nM > 100  & actTbl.Value_nM <= 1000);
nWeak    = sum(actTbl.Value_nM > 1000);
logInfo("効果量分布:"); %[output:1dfcaf72]
logInfo("  高活性         (IC50 <= 100 nM)    : %d 件", nHigh); %[output:6808382b]
logInfo("  中程度         (100 < IC50 <= 1000): %d 件", nMod); %[output:99581aac]
logInfo("  弱活性/不活性  (IC50 > 1000 nM)   : %d 件", nWeak); %[output:9b6dfcf9]
%[text] pIC50 値のヒストグラム（追加ツールボックス不要）
figure("Name", "EGFR IC50 分布", "Position", [100 100 580 420]); %[output:8b3e457a]
histogram(pIC50, 10, "FaceColor", [0.2 0.5 0.8]); %[output:8b3e457a]
xlabel("pIC50  (-log_{10}[IC50 in M])"); %[output:8b3e457a]
ylabel("化合物数"); %[output:8b3e457a]
title(sprintf("EGFR IC50 分布  (n=%d, ChEMBL より)", height(actTbl))); %[output:8b3e457a]
xline(7, "r--", "LineWidth", 1.5, "Label", "pIC50=7 (100 nM)"); %[output:8b3e457a]
xline(8, "g--", "LineWidth", 1.5, "Label", "pIC50=8 (10 nM)"); %[output:8b3e457a]
grid on; %[output:8b3e457a]
%[text] **読み方:** pIC50 = 9 - log10(IC50 \[nM\]) である。野生型 EGFR に対するエルロチニブの IC50 約 2 nM は
%[text] pIC50 = 9 - 0.301 = 8.70 で、非常に強力である。
%[text] ChEMBL の IC50 データは、同じシリーズの高活性と低活性の化合物がどちらも報告されるので、分布は対数正規に近く、超強力な化合物は少なく中程度の活性が多い右裾の形になりやすい。
%[text] 生の IC50 を線形スケールで描くと、値が小さい側に圧縮されて差が見えない。pIC50（対数）なら
%[text] 分布が広がり、強力な化合物どうしの差も見える。医薬化学者が対数スケールを好む理由である。
%%
%[text] ## セクション 5: 高活性化合物をフィルタする（IC50 \<= 100 nM）
logSection("S07", "セクション 5: 高活性化合物をフィルタする（IC50 <= 100 nM）", "Stories L2"); %[output:3e53b93d]
%[text] **概念:** 活性カットオフの設定。実際の創薬では、「活性カットオフ」でどの化合物を追跡する「ヒット」として扱うかを決定する。酵素阻害（IC50）の一般的なカットオフ:
%[text] - **一次スクリーニングカットオフ:** IC50 \< 10 uM (10,000 nM)
%[text] - **ヒット-to-リードカットオフ:** IC50 \< 1 uM (1,000 nM)
%[text] - **リード最適化目標:** IC50 \< 100 nM
%[text] - **臨床候補（競合 ATP 結合剤）:** IC50 \< 10 nM \
%[text] ここでは IC50 \<= 100 nM を高品質リードの選択基準として使用する。getChemblActivity は MinActivity\_nM でこのフィルタを API クエリ時に適用できるが、ここではワークフローを示すためにダウンロード後に適用する。
IC50_CUTOFF_NM = 100;
activeMask = actTbl.Value_nM <= IC50_CUTOFF_NM;
activeTbl  = actTbl(activeMask, :);
logInfo("活性カットオフ: IC50 <= %.0f nM", IC50_CUTOFF_NM); %[output:49d5c57a]
logInfo("活性化合物: %d / %d 件", height(activeTbl), height(actTbl)); %[output:378e5270]
%[text] IC50 昇順（最も強力なものを先頭）でソートする
activeTbl = sortrows(activeTbl, "Value_nM", "ascend");
logInfo("EGFR 阻害剤 上位 5 件（IC50 順）:"); %[output:7202caf5]
disp(activeTbl(1:min(5, height(activeTbl)), ... %[output:group:728581d9] %[output:116f4c79]
    ["MoleculeChEMBLID","Name","Value_nM","pIC50"])); %[output:group:728581d9] %[output:116f4c79]
%%
%[text] ## セクション 6: 活性化合物を SDF に保存する
logSection("S07", "セクション 6: 活性化合物を SDF に保存する", "Stories L2"); %[output:759420e9]
%[text] **概念:** SDF（構造データファイル）形式。SDF（Structure-Data File）は化学構造とメタデータをセットで格納する業界標準フォーマット。
%[text] 各「レコード」に含まれるもの:
%[text] - MOL ブロック（結合テーブル: 原子・結合・座標）
%[text] - オプションのデータフィールド（`$$$$` 区切りのキー-バリューペア） \
%[text] SDF ファイルは主要な化学ツールすべてで認識される: ChemDraw, Schrodinger Maestro, OpenBabel, RDKit, MOE, KNIME, ...
%[text] ヒットセットを SDF 形式で保存することは標準的な引き継ぎ手順: 計算化学者 --\> SDF --\> 医薬化学者（合成優先順位付けまたはベンダー発注）
if height(activeTbl) == 0 %[output:group:5262d6da]
    logWarn("保存する活性化合物がない -- SDF エクスポートをスキップ");
else
    % 活性化合物の SMILES を RDKit Mol オブジェクトに変換する。
    logInfo("%d 件の活性化合物を変換中...", height(activeTbl)); %[output:46b10c1c]
    validMols = {};
    validIdx  = [];
    for i = 1:height(activeTbl)
        smi = activeTbl.SMILES(i);
        if ~emk.mol.isValid(smi)
            logWarn("  [%d] 無効な SMILES のためスキップ: %s", i, smi);
            continue;
        end
        mol = emk.mol.fromSmiles(smi);
        validMols{end+1} = mol; %#ok<AGROW>
        validIdx(end+1)  = i;   %#ok<AGROW>
    end
    logInfo("変換成功: %d / %d 件", numel(validMols), height(activeTbl)); %[output:848d532b]
    if numel(validMols) > 0
        runDir  = makeRunDir("Prefix", "s07_egfr");
        sdfPath = fullfile(runDir, "egfr_actives.sdf");
        emk.io.writeSdf(validMols, sdfPath); %[output:38bbc623]
        logInfo("活性化合物 %d 件を保存: %s", numel(validMols), sdfPath); %[output:44363739]
        % メタデータを CSV として SDF の隣に保存する
        csvPath = fullfile(runDir, "egfr_actives_metadata.csv");
        writetable(activeTbl(validIdx, :), csvPath);
        logInfo("メタデータ CSV を保存: %s", csvPath); %[output:26ced734]
    end
end %[output:group:5262d6da]
%[text] **SDF ファイルの読み方:** MOL ブロックは "M  END" で終わり、レコードは "$$$$" で区切られる。
%[text] 座標は、RDKit が SDF の書き出し時に 2D 座標を自動生成して含める。レコード数は、"$$$$" を含む行を数えると確かめられる。
%%
%[text] ## セクション 7: エルロチニブに対する類似度スクリーニング
logSection("S07", "セクション 7: エルロチニブに対する類似度スクリーニング", "Stories L2"); %[output:78bde8eb]
%[text] **概念:** 類似度ガイドによるヒット選択。ChEMBL から活性化合物セットが得られたら、次の問いを立てられる: 「これらの活性化合物の中で、承認済み薬物（エルロチニブ）に構造的に最も近いものはどれか？」
%[text] **既承認薬に構造が近いことは一般に有利:**
%[text] - そのスキャフォールドは安全性が確認済み（主要なオフターゲット毒性なし）
%[text] - SAR（構造活性相関）が既によく理解されている
%[text] - 合成が容易な場合が多い（アナログ戦略） \
%[text] ECFP4（モルガン半径=2, 2048 ビット）フィンガープリントを計算し、全活性化合物のエルロチニブに対する Tanimoto 類似度で順位付けする。
%[text] ECFP4 は各原子から 2 結合以内の局所化学環境を捉える。この教材では、下のコードと同じく T \> 0.4 を「スキャフォールド特徴を共有する」目安として使う（教材内の目安。docs/cookbook.md の表）。同一スキャフォールドでは Tanimoto が 1.0 に近くなる。（Rogers & Hahn, 2010）
if ~exist("validMols", "var") || numel(validMols) == 0 %[output:group:83f82565]
    logWarn("有効な活性 mol が存在しない -- セクション 6 を先に実行してください");
else
    logInfo("%s に対する類似度スクリーニングを実行中...", ERLOTINIB_NAME); %[output:82663d30]
    % クエリフィンガープリント（エルロチニブ）を計算する
    mol_erl = emk.mol.fromSmiles(ERLOTINIB_SMILES);
    fp_erl  = emk.fingerprint.morgan(mol_erl, Radius=2, NBits=2048);
    % 全活性化合物のフィンガープリントを計算する
    logInfo("%d 件の活性化合物の ECFP4 フィンガープリントを計算中...", numel(validMols)); %[output:03bd20ea]
    dbFps = cell(1, numel(validMols));
    for i = 1:numel(validMols)
        dbFps{i} = emk.fingerprint.morgan(validMols{i}, Radius=2, NBits=2048);
        logProgress(i, numel(validMols), "フィンガープリント計算"); %[output:772ebbe4]
    end
    % エルロチニブに対する Tanimoto 類似度で順位付けする
    rankResult = emk.similarity.rankBy(fp_erl, dbFps, Inf, Metric="tanimoto");
    % 結果テーブルを構築する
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
    logInfo("エルロチニブに最も類似する活性化合物 上位 10 件（Tanimoto, ECFP4）:"); %[output:8983f83a]
    disp(rankTbl(1:min(10, nRanked), :)); %[output:5f87b13a]
    logInfo("Tanimoto スコア統計:"); %[output:907764be]
    logInfo("  最大値  : %.3f", max(rankedScores)); %[output:59486933]
    logInfo("  中央値  : %.3f", median(rankedScores)); %[output:745a0beb]
    logInfo("  最小値  : %.3f", min(rankedScores)); %[output:709b5683]
    % Tanimoto > 0.4（スキャフォールド類似閾値）の化合物数
    nSimilar = sum(rankedScores > 0.4);
    logInfo("エルロチニブと Tanimoto > 0.4: %d / %d 件", nSimilar, nRanked); %[output:98168431]
    % 上位ヒットの構造を可視化する
    logInfo("上位ヒットを可視化: %s (IC50 = %.1f nM, Tanimoto = %.3f)", ... %[output:8c045ae0]
        metaTbl.MoleculeChEMBLID(rankedIdx(1)), ... %[output:8c045ae0]
        metaTbl.Value_nM(rankedIdx(1)), ... %[output:8c045ae0]
        rankedScores(1)); %[output:8c045ae0]
    emk.viz.draw2d(validMols{rankedIdx(1)}, ... %[output:2d38e8de]
        Title=sprintf("%s  IC50=%.1f nM  Tan=%.3f", ... %[output:2d38e8de]
            metaTbl.MoleculeChEMBLID(rankedIdx(1)), ... %[output:2d38e8de]
            metaTbl.Value_nM(rankedIdx(1)), ... %[output:2d38e8de]
            rankedScores(1))); %[output:2d38e8de]
end %[output:group:83f82565]
%[text] **読み方:** エルロチニブに最も類似する化合物の Tanimoto スコアが 0.7 を超えれば、構造が
%[text] 非常に近い。上位化合物は ChEMBL ID から searchChembl で調べられる。
%[text] 別のクエリ（ゲフィチニブなど）で同じ活性セットを順位付けして上位を比べると、EGFR 阻害剤の化学多様性が見える。
%%
%[text] ## セクション 8: まとめと重要ポイント
logSection("S07", "セクション 8: まとめと重要ポイント", "Stories L2"); %[output:14b5e090]
%[text] **このストーリーで行ったこと:**
%[text] 1\. `emk.db.searchChemblTarget` を使って ChEMBL ターゲットデータベースでEGFR（CHEMBL203）を特定した。
%[text] 2\. `emk.db.getChemblActivity` を使って ChEMBL の査読済み文献からEGFR の IC50 レコードを 50 件ダウンロードした。
%[text] 3\. IC50 分布を調べ、対数スケール解析のために pIC50 に変換した。創薬における効果量の閾値を学んだ。
%[text] 4\. IC50 \<= 100 nM の活性カットオフを適用して高品質リードを選択した。
%[text] 5\. `emk.io.writeSdf` を使って活性化合物セットを SDF ファイルに保存した（化学構造交換の業界標準フォーマット）。
%[text] 6\. ECFP4 フィンガープリントを計算し、エルロチニブに対する Tanimoto 類似度で活性化合物を順位付けした（リガンドベースのヒット選択戦略）。
%[text] **導入した重要概念:**
%[text] - ChEMBL: 薬物様小分子のキュレーション済みバイオアクティビティデータベース
%[text] - IC50 / pIC50: 効果量の指標と対数スケール思考
%[text] - 創薬における活性カットオフの選択
%[text] - 化学構造交換の SDF フォーマット
%[text] - 構造類似度によるリガンドベースのヒット選択 \
%[text] **次のステップ:**
%[text] - F04 類似検索: FDA 薬物ライブラリに対する完全 LBVS キャンペーン
%[text] - A01 化学空間マッピング: PCA で EGFR 阻害剤の多様性を可視化
%[text] - A03 QSAR 回帰: 記述子から pIC50 予測モデルを構築 \
logInfo("S07 完了 -- EGFR バイオアクティビティ解析終了。"); %[output:15774417]
if exist("runDir", "var") %[output:group:67bb95cd]
    logInfo("ファイル保存先: %s", runDir); %[output:2e3c57af]
end %[output:group:67bb95cd]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:0803a8c9]
%   data: {"dataType":"text","outputData":{"text":"[07:28:49][INFO]  --- S07 | セクション 0: セットアップ  [Stories L2] ---\n","truncated":false}}
%---
%[output:593e9f49]
%   data: {"dataType":"text","outputData":{"text":"[07:28:49][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:72274c18]
%   data: {"dataType":"text","outputData":{"text":"[07:28:49][INFO]  S07: セットアップ完了\n","truncated":false}}
%---
%[output:4cb518b5]
%   data: {"dataType":"text","outputData":{"text":"[07:28:49][INFO]  --- S07 | セクション 1: ターゲット -- 腫瘍学の創薬における EGFR  [Stories L2] ---\n","truncated":false}}
%---
%[output:84d77046]
%   data: {"dataType":"text","outputData":{"text":"[07:28:49][INFO]  ストーリーターゲット: EGFR\n","truncated":false}}
%---
%[output:56430332]
%   data: {"dataType":"text","outputData":{"text":"[07:28:49][INFO]  参照化合物: Erlotinib\n","truncated":false}}
%---
%[output:48515a7c]
%   data: {"dataType":"text","outputData":{"text":"[07:28:49][INFO]    SMILES: C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1\n","truncated":false}}
%---
%[output:54e56671]
%   data: {"dataType":"text","outputData":{"text":"[07:28:49][INFO]  --- S07 | セクション 2: ChEMBL で EGFR を検索する  [Stories L2] ---\n","truncated":false}}
%---
%[output:887d7b95]
%   data: {"dataType":"text","outputData":{"text":"[07:28:49][INFO]  ChEMBL で EGFR ターゲットを検索中...\n","truncated":false}}
%---
%[output:9bbc228b]
%   data: {"dataType":"text","outputData":{"text":"[07:28:49][INFO]  searchChemblTarget: query='Epidermal growth factor receptor', TargetType='SINGLE PROTEIN'\n[07:28:51][INFO]  searchChemblTarget: found 3 target(s)\n","truncated":false}}
%---
%[output:4e4fbf1b]
%   data: {"dataType":"text","outputData":{"text":"[07:28:51][INFO]  ChEMBL ターゲット検索結果:\n","truncated":false}}
%---
%[output:3fe8d9db]
%   data: {"dataType":"text","outputData":{"text":"    TargetChEMBLID                      PreferredName                        Organism   \n    _______________    _______________________________________________    ______________\n\n    \"CHEMBL203\"        \"Epidermal growth factor receptor\"                 \"Homo sapiens\"\n    \"CHEMBL3608\"       \"Epidermal growth factor receptor\"                 \"Mus musculus\"\n    \"CHEMBL4295760\"    \"Epidermal growth factor receptor substrate 15\"    \"Homo sapiens\"\n\n","truncated":false}}
%---
%[output:15124ecd]
%   data: {"dataType":"text","outputData":{"text":"[07:28:51][INFO]  EGFR ターゲット確認: CHEMBL203 (Epidermal growth factor receptor, Homo sapiens)\n","truncated":false}}
%---
%[output:790007f1]
%   data: {"dataType":"text","outputData":{"text":"[07:28:51][INFO]  --- S07 | セクション 3: EGFR の IC50 バイオアクティビティデータをダウンロードする  [Stories L2] ---\n","truncated":false}}
%---
%[output:1d366233]
%   data: {"dataType":"text","outputData":{"text":"[07:28:51][INFO]  ChEMBL から EGFR IC50 データを取得中（最大 50 件）...\n","truncated":false}}
%---
%[output:1a67f39c]
%   data: {"dataType":"text","outputData":{"text":"[07:28:51][INFO]  getChemblActivity: target=CHEMBL203, type=IC50, maxRows=50\n[07:28:52][INFO]  getChemblActivity: received 50 raw activity records\n[07:28:52][INFO]  getChemblActivity: returning 50 records (of 50 raw)\n","truncated":false}}
%---
%[output:26acfdf4]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]  活性データセット: 50 化合物の IC50 データ\n","truncated":false}}
%---
%[output:3465554b]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]  カラム: MoleculeChEMBLID, Name, SMILES, ActivityType, Value_nM\n","truncated":false}}
%---
%[output:52fa2cc7]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]  IC50 統計（nM）:\n","truncated":false}}
%---
%[output:3a8e8d6d]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]    最小値  : 0.5 nM\n","truncated":false}}
%---
%[output:7be85e6f]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]    中央値  : 8650.0 nM\n","truncated":false}}
%---
%[output:6d6cb72c]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]    最大値  : 3000000.0 nM\n","truncated":false}}
%---
%[output:91678433]
%   data: {"dataType":"text","outputData":{"text":"    MoleculeChEMBLID    Name    Value_nM\n    ________________    ____    ________\n\n     \"CHEMBL68920\"       \"\"         41  \n     \"CHEMBL68920\"       \"\"        300  \n     \"CHEMBL68920\"       \"\"       7820  \n     \"CHEMBL69960\"       \"\"        170  \n     \"CHEMBL69960\"       \"\"         40  \n\n","truncated":false}}
%---
%[output:05a75a66]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]  --- S07 | セクション 4: IC50 分布を調べる  [Stories L2] ---\n","truncated":false}}
%---
%[output:09536347]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]  pIC50 統計:\n","truncated":false}}
%---
%[output:1ef4fce1]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]    最小値  : 2.52 (IC50 = 3000000.0 nM)\n","truncated":false}}
%---
%[output:31f7b7d0]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]    中央値  : 5.06 (IC50 = 8650.0 nM)\n","truncated":false}}
%---
%[output:1308204e]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]    最大値  : 9.35 (IC50 = 0.5 nM)\n","truncated":false}}
%---
%[output:1dfcaf72]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]  効果量分布:\n","truncated":false}}
%---
%[output:6808382b]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]    高活性         (IC50 <= 100 nM)    : 9 件\n","truncated":false}}
%---
%[output:99581aac]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]    中程度         (100 < IC50 <= 1000): 9 件\n","truncated":false}}
%---
%[output:9b6dfcf9]
%   data: {"dataType":"text","outputData":{"text":"[07:28:52][INFO]    弱活性\/不活性  (IC50 > 1000 nM)   : 32 件\n","truncated":false}}
%---
%[output:8b3e457a]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAkQAAAGkCAYAAADQTDpFAAAQAElEQVR4AeybbWwd2Xnfj3gpUhRsVHUtcZndVDSzNg0jbtZroySKhEZVNLYRpEiB7ofVKpYC0Ea61UJtJNVoIWRjhM2HUNsAjdAGCJFAqMCkgFGgSAt\/CCwgCFog2KDGJq0b5gNbQYwlKpv0Q5akVm\/M\/V\/y7B4OZ+6dmTsvZ878Vnx4zjzn7Xl+z9w7\/70kR3b5DwIQgAAEIAABCLScwIjhPwhAAAIQgEDwBEgQAv0JIIj682EUAhCAAAQgAIEWEEAQtaDIpAiBNhAgRwhAAALDEEAQDUOPtRCAAAQgAAEIBEEAQRREGduQBDlCAAIQgAAEyiOAICqPLTtDAAIQgAAEINAQAt4IoobwIkwIQAACEIAABAIkgCAKsKikBAEIQAAC3hIgME8JIIg8LQxhQQACEIAABCBQHQEEUXWsOQkCEGgDAXKEAAQaSQBB1MiyETQEIAABCEAAAkUSQBAVSZO92kCAHCEAAQhAIEACCKIAi0pKEIAABCAAAQhkI4AgivLiGgIQgAAEIACB1hFAELWu5CQMAQhAAAIQMAYGBwkgiA7y4AoCEOgSmJmZ6X4\/+BXnOzhj7yrtvL3Z8d+L2CN+Z7z9CCRxd\/3qy6L7xPmic7iGgM8EEEQ+V4fYKiOgN\/M4cwOIjvcbs3M1x\/ajrcbizJ1nx12f+tavVtdxpjFrdtxe92s1d319\/dAU+TTmDug6ahqP+uy1xqoye2a0dc+3Y64vTd+us627Rj732u1rLM40R361SWbH1caZXaexvX7x37W37gOZ+sWfwI4QqI8Agqg+9pzsGQG9yUfNhqg3\/+iYfHZcbXRc1\/LL1I9adL3myTTPbTVPPtfk0xxr7pjt2zHNtT71rT+u1bjmxo3JpzHNUV+ma9fifNFxzeln2l9r+s1JO6Z9ombX2nM0rr71D2o1V2tck2\/QOjvurrN9O5a0T9Rv17ltdI7ds6hW++s8u5\/68iVdWz8tBJpCAEHUlEoRZ20E9KavN\/9oAPJpLOov8lr765zonvJpLOqPXmuO5lq\/+vLZa7eVX+OuL66vOZobHZNPY\/Krr7Zs0zlxNuhcrbGxaq768qnfzzRHc6Nz5NNY1N\/Ea+XhWhNzIGYI5CGAIMpDjTUQ2CegB+F+t\/LGPbuIB5jdz90rrq9E7Vz1ZZpn22hf1zKN5zG7Vq01u4\/iiDM7buertb6yWsXh7q0zrbn+fn3toTXuHF3L7\/rK7Oss1+xZ8tk+LQRCJIAg8raqBFY1AT14XEs6352jvp2nvmvWr9b1236RDxjtZU3768y8ZvdRqz3UWtN11HSexuVXK3P79lq+vGbP0F4yXafZS3OtpV2TZt9Bc3SWPVetru0a9V2z\/iytu972dU6WPZgLAQgcJIAgOsiDqxYT0APFtSQUSXNcv\/ruel1bk199tcOYHoRaH91L13ZM42WaztF5ZZ6hvZPO0PlxFrdGe2iuxsowd2+dlXSGxlxLmtfP7663fff8fmsZg4B3BDwJCEHkSSEIoz0E9ABrwsNLMSrWfpUZNN5vbRFjOj\/Oiti7rj2Uj9jrfLW6Vr8s0xnWdIb6al0rOwb3LPoQqIsAgqgu8pzbGAJ6GMQ9JOJ8RSfV72yN6bxoHLq2Y2p1rXky9eVT31dTfIpz2Piie+hae2tftbpWX6a+fOrLdK02apoTNyafxqLzfb+2cSt2meJVK79M12lN87U2Zj4uCDSCAIJov0x6Mcv2L2laSED1j5rFoDf66Jh8djxrq7XaL26d9dvWztW1NfnsWvWtX62u7ZhaXcsvU1++QZZlbpq9Bs0pY1y5Kg9runbP0XXSmDsv2nfX5Vlv17ht0hk6Kzqma3et7btzrc9ttS6taS+Z1iet0ZjmJI3jh0DTCCCIuhWzL2y9uNXvuvhqGQHVPs5cDNFxjcnntupHzc7J4tcamV2jvmvWb9t+Y5pjx9XvZ7r\/ZZrvzpNPFvX35ux\/SxqTX7Y\/LVWj+TpPk9VX61qczx23fc2zZn1uGzemc+V350X7GnfNHZffvVbf+tTGmTtHfZnmqbVmr9XGmTuv37idp1bzlK81XctvLXpt56l1x6LXdj0tBJpEAEHUpGoRKwRKJqCHnCx6jHyyqD\/pOsvcMvdI2rufv4jY++3v25jytTYoNjtPrTs3eu2O0YdAUwggiJpSqfri5GQIQAACEIBA8AQQRMGXmAQhAAEIQAACEBhEYMQMmtGCcX3cq5+By\/qlu7GxYTAYcA9wD3APcA+08R7o93wMYYxPiParKFEk27881Ojmv3r1qllYWMBgwD3APVD5PfA7n\/2s+dPZWfO1+fnKz67yfW\/+a\/Nm9k9nzWd\/57OF51llHiGe9eqrr\/Y+FDj0gAzEgSDqFnLQJ0PdKb2b4A\/+4A\/M8vKyWV1dDcouXbqkFA\/lZv1ffO0b5suvX\/fSXv7K+djY42pk8wmxhtF825JrW\/JUfb\/whS+kvtc1v6lma\/pTP\/VTQb3PxtXD5tqE9yTFqmdg7yYM9BuCqFtYfTIkUSRTv+tK\/JqbmzPz3f9DC8mUkxJW6+ala\/mf++RL5oVPf95Lm3rxJYVoFKsbe1xfczRZbdx4SD7l2IZcD+Y5H9xr070nX3zxRZXUqHX9wfXn5nt5nvibJ4Kup+rWpPvXxtorTqDfEET7hZUQku1f0kAAAhCAAAQg0CICCKIWFTsp1eeee8589atfNWqT5vjgHzYG5deGPMWpLbm2JU\/VdHx83LzwwgtGra5DNeXXhjxVvzbdv8rXd0MQ+V6hCuLTi\/L8+b3fxanguNqOaEueAtyWXNuSp2pqhYL6h+zIEWOiZpr5X988uykdMYf\/dd2N\/GrT\/duEAnkkiJqAixghAAEIeETAiqDdXWOiZsc8CneYUKwM2jWH\/9mxYfZnLQQQRNwDEIAABJpIQILHiqC4+O2Y5sWNN8gnwWNlUFzYdkzz4sa98xGQlwQQRF6WhaAgAAEIHCTw+JvfNJsrK+bpZz6zNyDBs9fr\/z3tvP67VDY6+3jWrGyumKWnSx+cKcHzwUWfTtp5fbZgqMUEEEQtLj6pQwACpRCoblN9+jPIqoum1JP06c8gKzUANg+eAIIo+BKTIAQgECwB99Mf9eMskOTdT3\/Uj7NAUiWNmgggiGoCz7ENJkDoEPCJgBVB7idFPsVXYCxWBLmfFBW4PVu1nACCqOU3AOlDAAKBELDCSK0VR4GkFk3DCiO1VhxF53ANgawEEESHieGBAAQg0DwCVgSplSiSNS+LVBFbEaRWokiWaiGTINCHAIKoDxyGIAABCHhPQAJIJgFkzfug8wUoASSTALKWbydW7RHgu0sAQeTSoA8BCEDAUwJH33zTTC4ums73vvdhhBJC9kr9OLPjDWnXjq6ZxclFc61z7UDEEkLWoX6c2XFaCOQhgCDKQ401EIAABHwgYD8RSmiN\/D7EWUAM9hOhfm0Bx7BFiwkgiFpcfFKHAAQgAAEIQGCPAIJojwPfIdBAAoQMgQiBAH5kFsko8ZIfmSWiYSAnAQRRTnAsgwAEIOAVAYkh\/Ygsal4FWUwwEkNxPzorZnd2aSsBBJHHlSc0CEAAAhCAAASqIYAgqoYzp0AAAhAol4A+GdKnROWe4sXu+nRInxJ5EQxBFEHAiz0QRF6UgSAgAAEIDEnAiiG1rg25rY\/LrRhS65qPsRJTcwggiJpTKyKFAARaTODxN79pNldWzNPPfCaegj4hirP42dV6M5w2+3jWrGyumKWnS4mr9AlRnCUuYAACKQggiFJAYgoEIAABCEAAAmETQBCFXV+yg0AVBDgDAhCAQOMJIIgaX0ISgAAEIAABCEBgWAIIomEJtmE9OUIAAhCAAAQCJ4AgCrzApAcBCAROwP2Lsmg\/sNTdvyiL9gNLlXRqICBBVMOxHAkBCEAAAkMTkACK+8sy69P40If4sYEEUNxfllmfxv2IlCiaSgBB1NTKETcEIAABCGQkwHQIJBNAECWzYQQCEICANwSOvvmmmVxcNJ3vfe\/DmPRJkD4FSjKNfzi7Eb21o2tmcXLRXOtcOxCvPgnSp0BJpvEDC7iAQEYCCKJ9YDMzM0a2f0kDAQg0kEArQ5boSbLAgEj0JFlgqZJODQQQRF3oEkLr6+tGpn7XxRcEIAABCEAAAi0igCBqUbGbnyoZQAAChwgk\/bhM\/kOTcUAAAkkEEERJZPBDAAIQ8J2ARE\/Sj8vk17jvOaSML+l3h1x\/yq2YBoFYAl4JotgIK3DaH5Xpx2XqV3AkR0AAAhCAQAYC+t0hTVebZBrHIJCXAIKoS84KIYkh9buuxK+NjQ1j7cmTJyZksxB2nz0zzzw1G2PIdSC35rzO7HtDGe37779vZAf2vnvXGH0KlGAb3fED87vvX77fT7vdT7ZkcXE+fvI4lPfcRuTh3jumBf8hiDIW+ezZs2ZhYaFnS0tL5m73Dafpppv+\/v37h3KRT3i2t3fM1taWl7a9s60Qzb179w7FH61LUp7ReSFctyVXn\/J8++23zRtvvNF7b7DvEUW2N2\/eNN\/97nfN17\/+9QNnzHziEybJ4s7\/8j\/6J0ax+nqff\/\/e93vCb+u9rYGvaV9zSBuXT\/dvXMwrKysf3Gt69vXebAP+hiDKWNzl5WWzurraswsXLpipqanG2+TkpDl58uShPE6cONGjc+zYMTMxMeGljY+N92KMiz9am6Q8o\/NCuG5Lrj7lqU9v3nnnHfPF175hfuKNXzE\/UbD97R\/+e+Zv\/eCnzZkLP59775e\/ct6s\/8kfxb7efbnvP\/axj5mxsTHz0Y9+9NB7ki8xFhWHT\/dvXE56xtnn3aVLl0zo\/yGIuhW2PyrTj8vU77oSv+bm5sz8\/HzPpqenjcRC001iZ3x8PDYXgeiMdszo6KiX1ul0FGJs7NG69MszOrfp123J1bc8dTM+98mXzFQJ9j+v\/Kr57Tdvmvf\/7j\/Mv\/+LLynEVK+Xul4DL3VeMr\/x579hfqn7z8YwcWwiVcxp59l96259u3+jPKa7zzj7vNOzr3fzBPwNQbRfXAkh2f4lDQT6EWAMApUT0O\/VRA\/91z85bQZZdE0Tr\/VL1EfM3r+4+PdGjhjNixvHB4E0BBBEaSgxBwIQgICHBH7pd\/5fLyq1SdabEMA3iR2ZFT9uK78sgDRJoUYCCKI4+PggAAEINISAhFBDQi0kTAmfqBWyMZu0ngCCqPW3AAAgAAEIQKCtBMj7QwIIog9Z0IMABCAAAQhAoKUEEEQtLTxpQwACzSagX6YenIHp\/dJ1mnnMgUDbCSCI2n4HkD8EINAIAmduXTfnly+aU3fWevHqd4ckimQ9R+Sb\/DLNiwx5fbl2dM0sTi6aa51rXsdJcOERQBCFV1MyahEBUm03AYkdmYRP1OSXhUTI\/csy5RW9lg+DQF4CCKK85FgHAQhAwBMCEj5R8yS0wsKQ+HH\/uizuurDD2KiVBBBEXped4CAAAQhAAAIQqIIAgqgKypwBAQhAAAJDEdCnQ\/pUyFrc9VAHpIdNmQAAEABJREFUsLheAh6cjiDyoAiEAAEIQAACgwlIBFnTbNtXq2sMAsMQQBANQ4+1EIAABCCQhgBzIOA9AQSR9yUiQAhAAALxBNy\/LIufEaZXPzazmbl966OFQB4CCKI81FgDAQgcJMBV6QRun7tibl69YR6cnj1wlv3rslDE0ezjWbOyuWKWni4dyJMLCJRNAEFUNmH2hwAEIFABASuM1IYijirAxhEQ+IAAgugDFHT6EGAIAhBoEAGJImsNCptQIVArAQRRrfg5HAIQgEB+AhI9+VezEgIQcAnsCSLXQx8CEIAABCDgMQH3z+zdvschE1oDCCCIGlAkQoQABCAwiIB+b8jOcfvWF0KrvyhLsrT5MQ8CSQQQRElk8EMAAhCAgDcEJIT0aVCSadybYAmkkQQQRI0sG0FDAALxBPBCAAIQyEcAQZSPG6sgAAEIVErgzK3r5vzyRXPqzlql51Z92NrRNbM4uWiuda4dOFqfDOlToCTT+IEFXEAgIwEEUUZgTK+XAKdDAALtJSDRk2TtpULmRRFAEBVFkn0gAAEI1EjA\/RN8t19jSBwNgUYR8EwQNYodwUIAAhConYD+oizJag+uwAD0ozJ3O1275o7Rh0AeAgiiPNRYAwEIQMADAhJC+jQoyTTuQZiFhyAhFP3RmXyFH1TmhuztHQEEkXclISAIQAACEIAABKomgCCqmjjnQQACbSBQSY76ZEifAiWZxisJpKJD9CmQTMe5rfr6xEh+DAJ5CSCIuuRmZmaMa10XXxCAAAQaQUCiJ8kakUDKICV4oqal1qc+BoFhCCCIuvTW19eNte4lXxAYTIAZEIAABCAQFAEEUVDlJBkIQCBUArfPXTE3r94wD07PfpCiflT2wUW3o2vXuq7Gfc0+njUrmytm6elSbOz68ZgdUF9mr2khMAwBBJFDTz820ydFxhjHSxcCEICA\/wQkhKI\/OpPP\/8jTRyjxox+R2RXqy+S3PloI5CWAIMpLjnUQgAAEIFAZAYkeiZ+4A+XXeNwYvkEEGLcEEESWRMp2Y2PDWHvy5IkZxuw+dbf37983smgcFsnus2fmmadmYxymDlWsjbIt+1r1lGU5pwoOIZ9h78WyXi+7u7uHXoc6U58CyWxfr1Vdy5b+y\/qBNZoja2IdBsU9aLyJOdcds\/v+Ib6hG4Jov8Jpf1x29uxZs7Cw0LOlpSVz9+7dXPb222+bN954o7eP3a+u9syZM+a1114zat0YlKvwbG\/vmK2tLS9te2dbIZp79+4NrINe3BIJeWuWd51qfeHrFyuttWoZV1O3vtH+K6+8YhRr3jzrWFdXTeNy1b2lm7HM18vOzsHX4r9a\/WMTNb1WrU9917K8XuJyrMKXVFOx7Xf+oPF+a+saS8q1rnii566srHzwvmWfB+IcqiGIMlZ2eXnZrK6u9uzChQtmamoql73\/\/vvmnXfeMT\/66lXz5dev12o\/\/rO\/bL74M79ovvT68oE4XvrST\/foHDt2zExMTHhp42PjvRhPnjw5sA6Tk5Mmzby8NU1ap1qv\/8kfmS++9o0DfMuse1JNk858+Svne\/djHXySuKXx11XTuNhOnDjRuxfLfL1o7+PHj+d+LWZ5vcTlWIUvqaY7D3fMzCdmYl\/n8mu8iviKPCMp1yLPGGYvPePs8+7SpUu9+zvkbwiijNWdm5sz8\/PzPZuenjZ6g8prOvr52ZfNC5\/+fK32A5\/6nHnuxR8xz3\/qYCy6Voyd0Y4ZHR310jqdjkJMVQeJuvHx8VRz89Y0aZ2CfO6TL5VQ58\/H7vkDCTVNutemXnxJIdbCJolZGn+dNY2LTxA7Jb1edK9bi74ef\/4fv2isT32ZvXZbrVeMcbH74utX012zayaOdf\/nLGLy+xJ\/ljj65Zpln7LmTnefcfZ5p2ef7p2QDUG0X9319fX9Hg0EIAAB\/wicuXXdnF++aE7dWTsQnH5XSH9dZp3qy+S3via1a0fXzOLkornWuXYg7CPmSO9a4idqGjiyP64+BoE8BBBEeahVuIajIAABCCQRkOiR+Ikbl1\/jcWNN9Un0JFlTcyJufwggiPypBZFAAAIQgEAfAtFPhtzrPssYagaB2qNEENVeAgKAAAQgAIFBBCR++s0ZNN5vLWMQEAEEkShgEIAABBpIoN+PxfTjMo17k1bBgUR\/dFbw9mzXQgIIohYWnZQhAIFwCEj0SPxETf5wsjyYicSQPhFyTb6Ds7iCQDYCCKJsvJgNAQjEE8BbAwGJIB0r8RM1+e24+hgEINCfAIKoPx9GIQABCHhNQKInybwOnOAg4BkBBJFnBfE2HAKDAARqJXD73BVz8+oN8+D07IE4op8MudcHJjbkYvbxrFnZXDFLT5f6RqwfkbmmyfZafQwCWQkgiLISYz4EIAABTwhI\/PQLZdB4v7U+j7m\/OxTX9zl2YvOXgBVE\/kZIZBCAAAQgkIpA9EdnqRYxCQIQ6BFAEPUw8A0CEIBAswlIDOkTIdfka3ZWZUTPnhCIJ4AgiueCFwIQgAAEIACBFhFAELWo2KQKgTYQIEcIQAACeQggiPJQYw0EIAABDwnoR2SuKUR7rT4GAQgkE0AQJbNhxEsCBAUBCMQRcH93KK4ftwYfBCDwIQEE0Ycs6EEAAhDwlsCZW9fN+eWL5tSdNW9jLCKwtaNrZnFy0VzrXCtiO\/aAQGoC3gmi1JEzEQIQgAAEIAABCBREAEFUEEi2gQAEIAABCGQgwFTPCCCIPCsI4UAAAhCAAAQgUD0BBFH1zDkRAhBoAwFyhAAEGkUAQdSochEsBCAAAQhAAAJlEEAQlUGVPdtAgBwhAAEIQCAgAgiigIpJKhCAAAQgAAEI5COAIErihh8CEIAABCAAgdYQQBC1ptQkCgEINJnA7XNXzM2rN8yD07NNTmNg7LOPZ83K5opZero0cC4TiiHALnsEEER7HPgOAQhAAAIQgECLCSCIWlx8UocABNpAgBwhAIE0BBBEaSgxBwIQgAAEIACBoAkgiPbLOzMzY2T7lzQQaAwBAoUABCAAgeEJIIi6DCWE1tfXjUz9rosvCEAAAhCAAARaRABBFCm2RFHEVfMlx0MAAhCAAAQgUDYBBNE+YX0yJNu\/pIEABCDgFYEzt66b88sXzak7a17FVXQwa0fXzOLkornWuVb01uznO4Ga40MQ7RdAnwzJEEX7QGggAAEIQAACLSKAIMpY7I2NDWPtyZMnJq\/ZY3efPTPParbd3d34GLp+xelDjEmMFJ8sbx2qWKf4ZFVyTKxpwr2m+GRV8Aj1DPGTlVVn03097prd+NdqQl2jrxvFJ6upBqneL3XvynyOsS2x2WedWt03oRuCKGOFz549axYWFnq2tLRk7t69m8vu37\/fO3l7e8dsbW3Vbjs7h+N4+HDHqxjjOG3vbPdivHfv3sA66EUt7nlrlnedzlSQVdc6rqZxDOXLwjEvhzLW1VXTuFzKrvPjx4\/N06fPTJa6qrauNaHO37\/3ffP++++brfe2Br6m4+rQJJ9P928ct5WVld6zTs88Pfv0PhayIYgyVnd5edmsrq727MKFC2ZqaiqXnThxonfysWPHzMTERO2mOI4fP34gjvGxca9ijONkYzx58uTAOkxOTpo08\/LWNGldXbWOq2kcQ\/mycEzKcyrna2GY\/eqqaVzMZdd5dPSo6XRGjOqqmuWxJtT5Yx\/7mBkbGzMf\/ehHB76m4+rQJJ9P928cNz3j7PPu0qVLJvT\/EETdCtvfHdLvD6nfdSV+zc3Nmfn5+Z5NT0\/33pz0BpXHdEhntGNGR0drtU6n032j3TM3Fvl9idGNy+3bGNPw1wNkfHx8qJqlOSduTtUcxcWayyupr7mKMS52n3111jSOixh2SnpNHxk5YvRPtUqq4yC\/1irGuNh98U0cmzAjIyNmpDNSy2u1Sg6+3b\/R3PWMs887Pft074RsIyEnlyU3CSFZljUtm0u6EIAABCAAgWAJIIiCLS2JQQACEIAABCCQlsCHgijtCuZBAAIQgEDlBG6fu2JuXr1hHpyerfzsKg+cfTxrVjZXzNLTpSqP5SwIGAQRNwEEIAABCLSKAMlCII4AgiiOCj4IQAACEIAABFpFAEHUqnKTLATaQIAcIQABCGQngCDKzowVEIAABCAAAQgERgBBFFhB25AOOUIAAhCAAASKJoAgKpoo+0EAAhCAAAQg0DgCHgqixjEkYAhAAAIQgAAEGk4AQdTwAhI+BCDQDgJnbl0355cvmlN31oJOeO3omlmcXDTXOteCzrOXHN+8IoAg8qocBAMBCEAAAhCAQB0EEER1UOdMCECgDQTIEQIQaBABBFGDikWoEIAABCAAAQiUQwBBVA5Xdm0DAXKEAAQgAIFgCCCIgikliUAAAhCAAAQgkJcAgiiZHCMQgAAEIAABCLSEAIKoJYUmTQhAAAIQgEA8AbwigCASBQwCEIAABCAAgVYTQBC1uvwkDwEINIXA7XNXzM2rN8yD07OZQ27SgtnHs2Zlc8UsPV1qUtjEGgABBFEARSQFCEAAAhCAAASGI4AgGo4fqyHgAQFCgAAEIACBYQkgiIYlyHoIQAACEIAABBpPAEHUgBISIgQgAAEIQAAC5RJAEJXLl90hAAEIQAACEEhHoNZZCKJa8XM4BCAAAQhAAAI+EEAQ+VAFYoAABCAwgMCZW9fN+eWL5tSdtQEzPR5OEdra0TWzOLlornWupZjNFAgURwBBVBxLdoIABCAAAQhAoKEEghBEMzMzA\/GnmTNwEyZAAAL9CDAGAQhAoLEEghBEoi\/B45p81uRfX1+3l4dajbt2aAIOCEAAAhCAAASCJhCMIJLgcc0VOPIPqqLmWBs0t7XjJA4BCEAAAhAIlEAwgihaH4mbqI9rCEAAAhCAAAQgEEfAFURx41777KdAbpDWp1aiSKa+OyeurzmyuDF8EIAABCAAAQiETaDRgkhix5rEjMxeq7WlU19j9jqu1RzZoHlxa\/FBAAIQgECTCBArBA4TaLQgctORmJFZQWNbO0djth9t+41F525sbBhrT548MXnN7rv77Jl5VrPt7u7Gx9D1K04fYkxipPhkeetQxTrFJ6uSY2JNE+41xSez97aPbRW1GuYM8ZOVVefvvHbZ\/Oblf2fu\/+An41+vCbV1XzuKTzZMnmWv\/aGdHzK\/9me\/Zn7h\/V\/I\/f5adoxt2d99H9B9E7o1WhBZ0eO2rriRX6Yi2lb9qPUbi849e\/asWVhY6NnS0pK5e\/duLrt\/\/35v6+3tHbO1tVW77ewcjuPhwx2vYozjtL2z3Yvx3r17A+ugF7e4561Z3nU6U0FWXeu4msYxlM9ydO9ve5\/70r7yyivm7bffPlDnpJrmrdUw66qoc5aaqq5Rs3VO83oZhsUwa32q6TB5pFnre64rKyu9Z53eA\/TeoPexkK3RgigqftxrFU3XMgketfINa8vLy2Z1dbVnFy5cMFNTU7nsxIkTvVCOHTtmJiYmajfFcfz48QNxjI+NexVjHCcb4+nLv0sAABAASURBVMmTJwfWYXJy0qSZl7emSevqqnVcTeMYymc5\/uirV82XX7\/unb30pZ8277zzzqH61VXTuFpXUecsNVVdo2brXMfrII5ZnM+nmsbFV6TP91z1jLPPu0uXLvWeByF\/a7QgktCR2QKpL7PXaVuJJa2Tqd9v3dzcnJmfn+\/Z9PS00RtUXtM5ndGOGR0drdU6nY6x5sYiny8xunGNjn7Iy8aYpgZ6OIyPjw9VszTnxM2pmqO4WEti5\/o1VzE+P\/uyeeHTn\/fOnv\/UywrvUO3qrGnVdVaNrLm1y9LXeoGMi90Xn281LZOL77nqGWefd3r26d4J2UaanJzEi8zmoL5MwkY+tTLXJ3+caY4sbgwfBCAAAQhAAAJhE\/BSEKVFLrFj50rM2Gv15VcrUx+DAAQgAAEIQAACSQQaLYis2Im2Stb61JdFr+XDIAABCEAAAjUS4GiPCDRaELkc9elQP3Pn0ocABCAAAQhAAAIugWAEkZLSp0BJJrGkORgEIACByggUeNCZW9fN+eWL5tSdtQJ39W+rtaNrZnFy0VzrXPMvOCIKmkBQgkiix7WgK0dyEIAABCAAAQgURiAoQRT9dMiKI9HSmFoMAgUSYCsIQAACEAiEQKMFkSt4VA97rVbXEkEyey0fBgEIQAACEIAABKIEGi2IJHZkVvCob00+mRKWz\/Z1ndqYCAEIQAACEIBAKwg0WhDZCknwyFzRo2uZ9alv59NCAAIQgAAEIPAhAXrGBCGIVEgJHyt61JdPZn3qYxCAAAQgAAEIQCCOQKMFkYSPNSUX17c+tZqDQQACEGgfATKGAAQGEWi0INKnP9aUqO2rjV5bn\/wYBCAAAQhAAAIQcAk0WhApEX3yI1PfNQmgOL87hz4EQiFAHuETuH3uirl59YZ5cHo26GRnH8+alc0Vs\/R0Keg8Sc4\/Ao0XRBI+1hBA\/t1gRAQBCEAAAhBoAoHGCyIXsoRRv2t3rFl9ooUABCAAAQhAoEwCQQkiPiEq81ZhbwhAAAIQgEDJBGrcPihBVCNHjoYABCAAAQhAoMEEghFE+nTI\/ZGZrqPW4DoROgQgAIEQCJADBLwlEIQgkvCRGFLrkpbPmuunDwEIQAACEIAABFwCjRdEEkESPW5S9CEAgZoIcGxpBM7cum7OL180p+6slXaGDxuvHV0zi5OL5lrnmg\/hEEOLCDRaECGGWnSnkioEIAABCECgRAKNFkQlcmHreAJ4IQABCEAAAkESaLQg0o\/K9ClRkJUhKQhAAAIQgAAEKiNwUBBVdmxxByGKimPJThCAAAQgAIG2Emi8IFLhrChSq2tr+vTImvXRQgACEIAABCAAgSiBIASRkpIYkvhRX6brqMmPQQACEIAABCAAgSiBYARRNDGuIQCBNhMgdwhAAALZCAQliPSJULb0mQ0BCECgGQRun7tibl69YR6cnm1GwDmjnH08a1Y2V8zS06WcO7AMAvkIBCOI3B+XRVFoTBb1c91cAkQOAQhAAAIQKJJAMIJInw4liR6NpYGWtD7NWuZAAAIQgAAEINBcAp4KouqBIoaqZ86JEIAABCAAAV8IBCWI9EkQwsaXW4s4IAABCEBgIAEmeEMgKEHkDVUCgQAEIAABCECgUQQaLYj0aVDURD\/q07U+PdJYnA0ad9dsbGwYa0+ePDF5ze65++yZeVaz7e7uxsfQ9StOH2JMYqT4ZLYm\/dr79+8bWb85ZYwpPlmVHBNrmnSv+V7r\/fii9VE9ZVF\/HdeqsSxS5\/jXVlId+vgz1zRmL8Unq4NP2jNVz7zvq6zL\/0yKY+fWTPdN6NZoQSSRk9aKKuTZs2fNwsJCz5aWlszdu3dzmV70iml7e8dsbW3Vbjs7h+N4+HBHIRpfYozjtL2z3YvRrYutT7Q9c+aMee2114za6FiZ14pNQVbNMa6mcQzl873WNj6xdGulWtZRUzcG21dsZdc5S01V16hleb3YvKpuVdNLly6Z7373u7neW\/O+J9exToJDz4I6zk5z5srKSu9Zp3vA3t+6x0O1RguiIouiT4m0n23Vj7Pl5WWzurraswsXLpipqalcduLEid72x44dMxMTE7Wb4jh+\/PiBOMbHxr2KMY6TjfGLr33D\/MQbv9LXvvz6dfP3F\/+N+crFf9t33qB9DowPOFNzX\/7K+Vo4xtU0jqF8lqPW6DpqujdkUX9V1za+aJ3rqqnqGrWy6\/yT\/\/k\/mH\/67\/+lmf7zuwdep1lqkMQxmkud1z\/8z8+a37vye+a3\/85v53pvzfueXMe6yclJc\/LkSW\/z1DPOPu8kUntvZAF\/a7QgGiRe0tbNfsqk+eqrTbK5uTkzPz\/fs+npaaMHSF7TGZ3RjhkdHa3VOp2OsebGIp8vMbpxuX0b43OffMlMpbBTn\/ismXrxR0yauYXNefElYTSdCmvdSaipy87ta76CTIpR4zJ3TZV9na344upcS03j7rWS63xk5IjRP7HIy15rkzgWdr\/Hscni674+FeNIZ2So99e878tVrpOYHR8f9zbP6e4zzj7v9OxTXUK2kSYnJ\/EiUZTWcuTKkoAI6HcwAkqHVLoEqGkXQmBfT58+DSwj0mkKgUYLIkGWKJK5fV3Hmeb0M63pN84YBCAAAQhAIEwCZNV4QWRLKDGjT4rsNS0EIAABCEAAAhBISyAYQaSEJYrUYhCAAAQgcJAAVxCAQH8CQQmi\/qkyCgEIQAACEIAABOIJIIjiueCFQMMIEC4EIAABCAxDAEE0DD3WQgACEIAABCAQBAEEUUPKSJgQgEC7Cdw+d8XcvHrDPDg9GzSIsbUxM7k4aS6\/eznoPEnOPwIIIv9qQkQQgAAEIACBthKoLW8EUW3oORgCEIAABCAAAV8IIIh8qQRxQAACEGgDAXKEgKcEEESeFoawIAABCEAAAhCojgCCqDrWnASBNhAgRwhAAAKNJIAgamTZCBoCEIAABCAAgSIJIIiKpNmGvcgRAhCohcCZW9fN+eWL5tSdtVrOr+rQR7OPzObKpnnr429VdSTnQKBHAEHUw8A3CEAAAhCAAATaTCAqiNrMgtwhAAEIQAACEGgpAQRRSwtP2hCAAATaTYDsIXCQAILoIA+uIAABCEAAAhBoIQEEUQuLTsoQaAMBcoQABCCQhQCCKAst5kIAAhCAAAQgECQBBFGQZW1DUuQIAQhAAAIQKI4Agqg4luwEAQhAoDQCt89dMTev3jAPTs+WdoYPG4+tjZnJxUlz+d3LPoRDDC0i4K0galENSBUCEIAABCAAgZoJIIhqLgDHQwACEIBAqwmQvCcEEESeFIIwIAABCEAAAhCojwCCqD72nAwBCLSBADlCAAKNIIAgakSZCBICEIAABCAAgTIJIIjKpMvebSBAjhCAAAQgEAABBFEARSQFCEAAAhCAAASGI4Ag2uc3MzNjZPuXHzb0IAABCHhA4Myt6+b88kVz6s6aB9GUF8Kj2Udmc2XTvPXxt8o7hJ0hEEMAQdSFIiG0vr5uZOp3XXxBAAIQgAAEWkWg7ckiiNp+B5A\/BCAAAQhAAAIGQdS9CfTJULfhCwIQgEDABEgNAhDoRwBBtE9HPyqTDRJHGxsbxtqTJ09MXts\/1uw+e2ae1Wy7u7vxMXT9itOHGBMZZYgxMc+y+WeIMTHPjDFmzrWGGDPlmhBf5jwzciwixkx79InPdBnsmt3412qfdQfO7+7h+2t6VwF2Le97K+vyP5ei7OyzTm23JMF\/IYj2SywhJJMo2nfFNmfPnjULCws9W1paMnfv3s1l9+\/f7+2\/vb1jtra2aredncNxPHy441WMcZyyxhiXZ9y+Rfqyxpj37Oi6LLnWFWM05qTrfvFlyTNp\/yL8\/WIsYv\/Hjx+bp0+fmWHyLTvGIvJ82H0v0hvP9tZ2rvfWvO\/JdayT0NCzoI6z05y5srLSe9bpmadnn+oSsiGIutUdJIK6Uz74Wl5eNqurqz27cOGCmZqaymUnTpzo7Xns2DEzMTFRuymO48ePH4hjfGzcqxjjOGWNMS7PuH2L9GWNsaizs+RaV4xpc+0XX5Y8056XZ16\/GPPsF10zOnrUdDojRvlGx9Jelx1j2jj6zRsf33vf+chHPpLrvTXve3Id6yYnJ83Jkye9zVPPOPu8u3Tpkgn9PwRRxgrPzc2Z+fn5nk1PT\/fenPQGlcd0dGe0Y0ZHR1NYeXM6nU73jXbP3Fjk9yVGNy63nyVGzbXm7lF2X2dWzVFnWkuTn+ZWHWOauOycpPjkt2bn1tUqjjIZHhk5YvRP5+TNUWvLjDFvXO66kZERhWhGOiNDvb\/meU+ueo2EoQRg1eemPU\/POPu807OvV5iAv+3deQEnmCY1+6MyfVKkfpo1zIEABCAAAQhAoAQCNW2JINoHLyEk27+kgQAEIOAVgdvnrpibV2+YB6dnvYqr6GDG1sbM5OKkufzu5aK3Zj8I9CWAIOqLh0EIQAACECiYANtBwEsCCCIvy0JQEIAABCAAAQhUSQBBVCVtzoJAGwiQIwQgAIEGEkAQNbBohAwBCEAAAhCAQLEEEETF8mzDbuQIAQhAAAIQCI4Agii4kpIQBCAAAQhAAAJZCRwWRFl3YD4EIAABCJRO4Myt6+b88kVz6s5a6WfVecCj2Udmc2XTvPXxt+oMg7NbSABB1MKikzIEIAABCBgDAwi4BBBELg36EIAABCAAAQi0kgCCqJVlJ2kItIEAOUIAAhBITwBBlJ4VMyEAAQhAAAIQCJQAgijQwrYhLXKEAAQgAAEIFEUAQVQUSfaBAAQgAAEIQKCxBDwWRI1lSuAQgAAEIAABCDSMAIKoYQUjXAhAoJ0Ebp+7Ym5evWEenJ4NGsDY2piZXJw0l9+9HHSeB5LjwgsCCCIvykAQEIAABCAAAQjUSQBBVCd9zoYABNpAgBwhAIEGEEAQNaBIhAgBCEAAAhCAQLkEEETl8mX3NhAgRwhAAAIQaDwBBFHjS0gCEIAABCAAAQgMSwBBNJggMyAAAQhAAAIQCJwAgijwApMeBCAAAQhAIB2Bds9CELW7\/mQPAQg0hMCZW9fN+eWL5tSdtYZEnC\/MR7OPzObKpnnr42\/l24BVEMhJAEGUExzLIAABCDSNAPFCAALJBBBEyWwYgQAEIAABCECgJQQQRC0pNGm2gQA5QgACEIBAXgIIorzkWAcBCEAAAhCAQDAEEEQNKiWhQgACEIAABCBQDgEE0T7XmZkZI9u\/pIEABCAAAQhAoB4CtZyKIOpilxBaX183MvW7Lr4gAAEIQAACEGgRAQRRi4pNqhCAAAS8IEAQEPCQAIKoWxR9MtRt+IIABCDgLYHb566Ym1dvmAenZ72NsYjAxtbGzOTipLn87uUitmMPCKQmgCBKjWpv4sbGhrH25MkTk9f2djNm99kz86xm293djY+h61ecPsSYyChDjIl5ls0\/Q4yJeWaMMXOuxcYYfz9lzOEAi4T4Muc5TAyD1ibEeCCPQXv0GS8iV72eZT6\/pnfNrkLM\/d6a9z2ZdYd4edPbAAAQAElEQVSfZ\/ZZp7ZXlMC\/IYicAuv3hwZ9WnT27FmzsLDQs6WlJXP37t1cdv\/+\/d7J29s7Zmtrq3bb2Tkcx8OHO17FGMcpa4xxecbtW6Qva4xFnZ0l17piTJtrv\/iy5Jn2vDzz+sWYZ7+4NcPmur2z7f9reudhL8Z79+7lem\/N+55cxzoJDT0L6jg7zZkrKyu9Z52eeXr29QoT8DcE0X5x04ghTV1eXjarq6s9u3DhgpmamsplJ06c0Hbm2LFjZmJionZTHMePHz8Qx\/jYeHyMHsRrmWWNMS5Pu1dZbdYYi4ojS651xZg2137xZckz7Xl55vWLMc9+cWuGzbWKGOPizuIbH9973zl58mSu99a878l1rJucnDQ+56lnnH3eXbp0qfc8CPkbgqhb3bRiqDvVzM3Nmfn5+Z5NT0\/3BI3epPKY9uuMdszo6Git1ul0jDU3Fvl8idGNy+1niVFzrbl7lN3XmVVz1JnW0uSnuVXHmCYuOycpPvmt2bl1tYqjTIba31reHLW+zBjzxuWuGxkZUYhDvbfmeT+uY42EogRgHWenOVPPOPu807OvV5iAv+3deQcTbOWVRJG1VgIgaQhAAAIQgECLCSCIusXX7w251nXxBQEIQAACwRMgQQh8SABB9CELehCAAAS8JXDm1nVzfvmiOXVnzdsYiwjs0ewjs7myad76+FtFbMceEEhNAEGUGhUTIQCBphEgXghAAAJpCSCI0pJiHgQgAAEIQAACwRJAEAVb2jYkRo4QgAAEIACBYgggiIrhyC4QgAAEIAABCDSYgNeCqMFcCR0CEIAABCAAgQYRQBA1qFiECgEIQAACQRIgKQ8IIIg8KAIhQAACEIAABCBQLwEEUb38OR0CEGgDgQJyvH3uirl59YZ5cHq2gN383WJsbcxMLk6ay+9e9jdIIguSAIIoyLKSFAQgAAEIQAACWQggiLLQYi4E4gnghQAEIACBhhNAEDW8gIQPAQhAAAIQgMDwBBBEaRgyBwIQgAAEIACBoAkgiIIuL8lBAAIQgAAE0hNo80wEUZurT+4QgAAEIAABCPQIIIh6GPgGAQhAoA0EyBECEEgigCBKIoMfAhCAgEcEzty6bs4vXzSn7qx5FFXxoTyafWQ2VzbNWx9\/q\/jN2RECfQggiPrAYQgCTSNAvBCAAAQgkI8AgigfN1ZBAAIQgAAEIBAQAQRRo4pJsBCAAAQgAAEIlEEAQVQGVfaEAAQgAAEIQCA\/gRpWIohqgM6REIAABCAAAQj4RQBB5Fc9iAYCEIBAGwiQIwS8I4Ag8q4kBAQBCEAAAhCAQNUEEERVE+c8CLSBADlCAAIQaBgBBFHDCka4EIBAOwncPnfF3Lx6wzw4PRs0gLG1MTO5OGkuv3s56DxJzj8CCCL\/atKEiIgRAhCAAAQgEBQBBFFQ5SQZCEAAAhCAAATyEIgXRHl2CmDNzMxMAFmQAgQgAAEIQAACWQkgiPaJIYb2QdBAAAIQaBEBUoWAJYAg2iexvr6+36OBAAQgAAEIQKBtBBBEbas4+UKgVQRIFgIQgEA6AgiidJw+mLWxsWGsPXnyxOQ1u+Hus2fmWc22u7sbH0PXrzh9iDGRUYYYE\/Msm3+GGBPzzBhj5lxriDFTrgnxZc4zI8ciYsy0R5\/4zvzHZfPV5X9mPv5\/\/0\/867XPWhuDXs8yn1\/T788+Mpsrm+bnHv7cB++19j03tPb+\/ftGVlZeeZ9Pdp0bl2nBfwiijEU+e\/asWVhY6NnS0pK5e\/duLtOLQEdvb++Yra2t2m1n53AcDx\/uKETjS4xxnLLGGJdn3L5F+rLGWNTZWXKtK8a0ufaLL0ueac\/LM69fjHn2i655\/Pixefr0mRkm3+2dbf9f0933IgX5u7\/7u733Wft+G2J75swZ89prrxm1ZeT3yiuvmLfffjvXM0rPtpWVlQ9qoGef6hKyIYgyVnd5edmsrq727MKFC2ZqaiqXnThxonfysWPHzMTERO2mOI4fP34gjvGxca9ijOOUNca4POP2LdKXNcaizs6Sa10xps21X3xZ8kx7Xp55\/WLMs190zejoUdPpjBjlGx1Le112jGnj6DdvfHzvfWfm8\/\/AfPn1617aS1\/66d5744++enWo+H78Z3\/ZfPFnftF86fXlofaJ46QY33nnHXPy5Mlczyg92\/SMs8+7S5cu9XIO+Zvngsg\/9HNzc2Z+fr5n09PTvTcnvUHlMWXXGe2Y0dHRWq3T6XTfaPfMjUV+X2J043L7WWLUXGvuHmX3dWbVHHWmtTT5aW7VMaaJy85Jik9+a3ZuXa3iKJPhkZEjRv90Tt4ctbbMGPPG5a4bGRlRiObYR\/6GeeHTn\/fSnv\/Uy70Yn599eaj4fuBTnzPPvfgj5vnufkXnqj0VZJ5nk12jZ5x93unZp\/1Ctr07L+QMyQ0CEIAABCDgOwHiq50AgsgpAX9678CgCwEIQAACEGgRAQRRi4pNqhCAQG0EODgjgSPdHxBmXMJ0CAxFAEE0FD4WQwACEIAABCAQAgEEUQhVJIf6CRABBEomcPvcFXPz6g3z4PRsySfVu\/3Y2piZXJw0P\/aHX6s3EE5vHQEEUetKTsIQgAAEIAABCEQJIIiiROKv8UIAAhCAAAQgEDABBFHAxSU1CEAAAhCAQDYC7Z2NIGpv7ckcAhCAAAQgAIF9AgiifRA0EIAABNpAgBwhAIF4AgiieC54IQABCEAAAhBoEQEEUYuKTaptIECOEIAABCCQhwCCKA811kAAAhComMCZW9fN+eWL5tSdtYpPrva4R7OPzObKpvn9L\/x6tQdzWusJIIgadgsQLgQgAAEIQAACxRNAEBXPlB0hAAEIQAACEBiOQOWrEUSVI+dACEAAAhCAAAR8I4Ag8q0ixAMBCECgDQTIEQKeEUAQeVYQwoEABCAAAQhAoHoCCKLqmXMiBNpAgBwhAAEINIoAgqhR5SJYCEAAAhCAAATKIIAgKoNqG\/YkRwhAAAIQgEBABBBEARWTVCAAgXAJ3D53xdy8esM8OD0bbpLdzMbWxszk4qT5sT\/8WveKLwhURyBJEFUXASdBAAIQgAAEIACBmgkgiGouAMdDAAIQgECdBDgbAnsEEER7HPgOAQhAAAIQgECLCSCIWlx8UodAGwiQIwQgAIE0BBBEaSgxBwIQgAAEIACBoAkgiIIubxuSI0cIQAACEIDA8AQQRMMzZAcIQAACpRM4c+u6Ob980Zy6s1b6WXUe8Gj2kdlc2TS\/\/4VfrzMMzm4hAe8FUQtrQsoQgAAEIAABCFRMAEG0D3xmZsbI9i9pIAABCEAAAlUS4KyaCSCIugWQEFpfXzcy9buuVn2995eb5n9957fMe395P+i832tJnipiW3JtS56q6ZNH75u\/evfPzJPH7+sSC4BAm+7fJpQLQdSEKpUc43tdIfS\/b\/9WyafUv31b8hTptuTaqDxVmCHsaVcI\/dVffH+IHVjqG4E23b++sY+LB0EURwUfBCAAAQhAAAKtIoAgyljujY0NU4TZY9\/7i\/vmr7qf0NRpnU6nF87W\/39wIJaes\/vNhxiT+HTD632liTEpz6S9M\/oPsHPX9gLsfksTo7tumH7WXLvh9b6qjDFLfr3gut+i8WXNM8uZWed2w+t9RWPMuk\/S\/JGRvbfr6Os0aX6cvxdg91tZMcadmdVna6pPT7KurWp+F2Hva1iONtdhapqUcy\/A7rcinlfao7tV8F97r7Dg0xw+wRdeeMHMzc2Zs2fPmoWFhaFN+yiq\/\/ar\/8L8p194tVZTDHGxJPnrjtc9P0uMWea6Zwzbr+PcrGdmnT8sk6zrk+JL8mfdv4j5ZcfyJ\/\/jv+plam7\/5jdzv1+UHWORHO\/88X\/PnWcRcfTboyiORe0TF6vdW8+aop5ZegbqWdi7EQP8hiBKWdQXuoJoeXnZrK6uYjDgHuAeqPwe+Ny3v22Of+c75s1vfavys6t83\/vWm98y3zn+HfPtz3076DyrZFrUWXoGpnxkNnIagihD2aSM5+fnDQYD7gHuAe4B7oFQ74GkvPQMzPDIbNxUBFG3ZPbP7fUn9+p3XXxBAAIQgAAEINAiAgii\/WJLCMn2L2kgAAEIBEqAtCAAgTgCCKI4KvggAAEIQAACEGgVAQRRq8qdnKx+XChLnhHOSOh5Kj\/XwqlcfCY21\/jRMLw2R9uGkVVyFuSZzIaR8gggiMpj25id9eajHxfK1G9M4DkCDT0\/i0S1tGZ9Ibaqp81T\/RBzVE42R7W6DtlUR+UpUz\/UXJWbcpSpH2qeTcoLQdSkavVi5RsEIBBHQA+WOD8+CEAAAmkIIIjSUAp8Dg+S8Aqs\/+OUhZfZ4YyUp+zwSHge5cnrNby6klECgYrdCKKKgft6nN5oZSG\/2Yaen3tvqY4y5ez6Q+wrT1kbcg2xftGcbC1VT\/Wj41xDoCwCCKKyyDZsX73xyPQm1LDQCTdCQHWMuLiEgI8EYmPSe5DuYZn6sZMCcNr8Qs6xaWVCEDWtYiXE26YXpM3VtiXgrH3LkHOrHW6NAaiueojWGAJHF0xA9ZQVvC3b5SSAIMoJjmXNI6A3Hpkit636WEkE2BYCEEgkIIGbOMhALQQQRLVg9+tQiQO9OGXq+xUd0WQloBqqljL1s65v0nzlpzxl6jcpdmKNJ6A6qp4y9eNnNd+r3JSjTP3mZ9T8DBBEza9hIRnoBSnLsFljp7YhT+Uoa2yRMgSuPGUZljRyahtytIVRrjJ7HWqrHGWh5te0vBBETasY8UIAAhCAAAQgUDiBZEFU+FFsCAEIQAACEIAABPwkgCDysy5EBQEIQAACFRHgGAiIAIJIFDAIQAACEIAABFpNAEHU6vKTPATaQIAcIQABCAwmgCAazIgZEIBADAH9uXCMuxaXYrFWSwAVHWpzVKsjbas+BgEIDEcAQTQcP1Z7QIAQqiegB7Fvfy6seGTV06juROUnsyeqr1rYa1oIQCA\/AQRRfnashEClBPTgs2YPtte2tX611hdtNWbNjtnrMlqdUca+\/fbUmdbsPHttW+tXa33RVmPW7Ji9Tmo1L2ksyT9ozaDxpH3xQwAC6Qk0QBClT4aZEAiZgD4NUH621UNSfdfk0xxr7pjt2zHNtT71rX9Qq7laN2heneM2PtvamHVtTT43Rut3WzuuudavvvUX2Sbtm+S3ZyuuQXPsXFoIQCCZAIIomQ0jEPCWgB6AehBGA5RPY1F\/9FpzNNf61ZfPXofUKi\/lF81JPo1F\/dFrzdFc61dfPnsdbTUe9XENgVQEmFQrAQRRrfg5HAKHCehh69rhGf097gN5mH36n5Jv1I1HfXcXXcvks636ZVoZrGzsbqu+rF8uiiU6R9fy91vHGAQgUAwBBFExHNkFAoUS0EPQmh6KeTe3e6gdZp9+52vfOIuu0RzF4Zp8mqfW+m1f\/irNnq9WMRRxtvbRfvtmdF3EvuwBAQgUTwBBVDxTdoRArQTsQ1cPYTcQXdsx1z9sX\/vGWZZ9tV6xydSPrsmLeQAAAnxJREFUrpXf9enamuvP2tceWhM9U9d2TON5TfvkXcs6CECgWgIIomp5c1rIBMgtNwGJD4kHWXQTjbk+XWuezPWH0FdOyk+5qNW1+hgEIFA+AQRR+Yw5AQKFE9CDUg\/M6MbyaUx+9dVa07UdU6vruDHrS2qja5PmZfUrHmvuWp3nXmfta732ja6TT2Pyq6\/Wmq7tmFpdx41ZX52tYlOMdcbA2RAIgQCCKH0VmQmBygjoIWfNPux0rQBsK7\/6rsmnOTL1k8ai45orX5mmM9x41JfPnqm+NY1Zf57Wrret9lXfNfns3uonjWmOO66+fGWZ9lcsass6g30hAIHDBBBEh5nggUDtBPQwtGaDsddq43yuP27c+txWa2SuL01fa\/TQTjvXztM611y\/9rOmOXYsbWvXar7WW9O1zF7bVj7XrF+t67d9+WX2Oqm1c2zrzovzaTzqT7p2c9Q6XUfnyo9BYDgC7VyNIGpn3ckaAkMTKPpBrP2s9QtOcyQEZOprrlprug7VbI5qlaNt1ccgAIHhCCCIhuPHaggUToCH3GGkUSa6lh2eiScNAeZAAAKHCSCIDjPBAwEIQAACEIBAywggiFpWcNJtAwFyhAAEIACBrAQQRFmJMR8CEIAABCAAgeAIIIgaWFJChgAEIAABCECgWAIIomJ5shsEIAABCEAAAsUQqHQXBFGluDkMAhCAAAQgAAEfCSCIfKwKMUEAAhBoAwFyhIBHBBBEHhWDUCAAAQhAAAIQqIcAgqge7pwKgTYQIEcIQAACjSGAIGpMqQgUAhCAAAQgAIGyCCCIyiLbhn3JEQIQgAAEIBAIAQRRIIUkDQhAAAIQgAAE8hP4awAAAP\/\/tmOWEgAAAAZJREFUAwDz6fx9Ej+aOAAAAABJRU5ErkJggg==","height":420,"width":580}}
%---
%[output:3e53b93d]
%   data: {"dataType":"text","outputData":{"text":"[07:28:53][INFO]  --- S07 | セクション 5: 高活性化合物をフィルタする（IC50 <= 100 nM）  [Stories L2] ---\n","truncated":false}}
%---
%[output:49d5c57a]
%   data: {"dataType":"text","outputData":{"text":"[07:28:53][INFO]  活性カットオフ: IC50 <= 100 nM\n","truncated":false}}
%---
%[output:378e5270]
%   data: {"dataType":"text","outputData":{"text":"[07:28:53][INFO]  活性化合物: 9 \/ 50 件\n","truncated":false}}
%---
%[output:7202caf5]
%   data: {"dataType":"text","outputData":{"text":"[07:28:53][INFO]  EGFR 阻害剤 上位 5 件（IC50 順）:\n","truncated":false}}
%---
%[output:116f4c79]
%   data: {"dataType":"text","outputData":{"text":"    MoleculeChEMBLID    Name    Value_nM    pIC50 \n    ________________    ____    ________    ______\n\n     \"CHEMBL304271\"      \"\"       0.45      9.3468\n     \"CHEMBL67057\"       \"\"        4.5      8.3468\n     \"CHEMBL136491\"      \"\"         14      7.8539\n     \"CHEMBL302552\"      \"\"         22      7.6576\n     \"CHEMBL69960\"       \"\"         40      7.3979\n\n","truncated":false}}
%---
%[output:759420e9]
%   data: {"dataType":"text","outputData":{"text":"[07:28:53][INFO]  --- S07 | セクション 6: 活性化合物を SDF に保存する  [Stories L2] ---\n","truncated":false}}
%---
%[output:46b10c1c]
%   data: {"dataType":"text","outputData":{"text":"[07:28:53][INFO]  9 件の活性化合物を変換中...\n","truncated":false}}
%---
%[output:848d532b]
%   data: {"dataType":"text","outputData":{"text":"[07:28:53][INFO]  変換成功: 9 \/ 9 件\n","truncated":false}}
%---
%[output:38bbc623]
%   data: {"dataType":"text","outputData":{"text":"[07:28:54][INFO]  writeSdf: wrote 9 molecules to 'result\\runs\\20261223_072853_s07_egfr\\egfr_actives.sdf'\n","truncated":false}}
%---
%[output:44363739]
%   data: {"dataType":"text","outputData":{"text":"[07:28:54][INFO]  活性化合物 9 件を保存: result\\runs\\20261223_072853_s07_egfr\\egfr_actives.sdf\n","truncated":false}}
%---
%[output:26ced734]
%   data: {"dataType":"text","outputData":{"text":"[07:28:54][INFO]  メタデータ CSV を保存: result\\runs\\20261223_072853_s07_egfr\\egfr_actives_metadata.csv\n","truncated":false}}
%---
%[output:78bde8eb]
%   data: {"dataType":"text","outputData":{"text":"[07:28:54][INFO]  --- S07 | セクション 7: エルロチニブに対する類似度スクリーニング  [Stories L2] ---\n","truncated":false}}
%---
%[output:82663d30]
%   data: {"dataType":"text","outputData":{"text":"[07:28:54][INFO]  Erlotinib に対する類似度スクリーニングを実行中...\n","truncated":false}}
%---
%[output:03bd20ea]
%   data: {"dataType":"text","outputData":{"text":"[07:28:54][INFO]  9 件の活性化合物の ECFP4 フィンガープリントを計算中...\n","truncated":false}}
%---
%[output:772ebbe4]
%   data: {"dataType":"text","outputData":{"text":"\r[#---------]  11% (1\/9) フィンガープリント計算\r[##--------]  22% (2\/9) フィンガープリント計算\r[###-------]  33% (3\/9) フィンガープリント計算\r[####------]  44% (4\/9) フィンガープリント計算\r[######----]  56% (5\/9) フィンガープリント計算\r[#######---]  67% (6\/9) フィンガープリント計算\r[########--]  78% (7\/9) フィンガープリント計算\r[#########-]  89% (8\/9) フィンガープリント計算\r[##########] 100% (9\/9) フィンガープリント計算\n","truncated":false}}
%---
%[output:8983f83a]
%   data: {"dataType":"text","outputData":{"text":"[07:28:55][INFO]  エルロチニブに最も類似する活性化合物 上位 10 件（Tanimoto, ECFP4）:\n","truncated":false}}
%---
%[output:5f87b13a]
%   data: {"dataType":"text","outputData":{"text":"    Rank       ChEMBLID       Name    IC50_nM    Tanimoto_Erlotinib\n    ____    ______________    ____    _______    __________________\n\n     1      \"CHEMBL136491\"     \"\"        14           0.37313      \n     2      \"CHEMBL133024\"     \"\"       100           0.36364      \n     3      \"CHEMBL137364\"     \"\"        64               0.3      \n     4      \"CHEMBL68920\"      \"\"        41           0.18605      \n     5      \"CHEMBL304271\"     \"\"      0.45           0.17143      \n     6      \"CHEMBL67057\"      \"\"       4.5           0.16514      \n     7      \"CHEMBL67057\"      \"\"       100           0.16514      \n     8      \"CHEMBL302552\"     \"\"        22           0.16505      \n     9      \"CHEMBL69960\"      \"\"        40           0.15842      \n\n","truncated":false}}
%---
%[output:907764be]
%   data: {"dataType":"text","outputData":{"text":"[07:28:55][INFO]  Tanimoto スコア統計:\n","truncated":false}}
%---
%[output:59486933]
%   data: {"dataType":"text","outputData":{"text":"[07:28:55][INFO]    最大値  : 0.373\n","truncated":false}}
%---
%[output:745a0beb]
%   data: {"dataType":"text","outputData":{"text":"[07:28:55][INFO]    中央値  : 0.171\n","truncated":false}}
%---
%[output:709b5683]
%   data: {"dataType":"text","outputData":{"text":"[07:28:55][INFO]    最小値  : 0.158\n","truncated":false}}
%---
%[output:98168431]
%   data: {"dataType":"text","outputData":{"text":"[07:28:55][INFO]  エルロチニブと Tanimoto > 0.4: 0 \/ 9 件\n","truncated":false}}
%---
%[output:8c045ae0]
%   data: {"dataType":"text","outputData":{"text":"[07:28:55][INFO]  上位ヒットを可視化: CHEMBL136491 (IC50 = 14.0 nM, Tanimoto = 0.373)\n","truncated":false}}
%---
%[output:2d38e8de]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAkQAAAGkCAYAAADQTDpFAAAQAElEQVR4AeydB4AV1dmG34sKqCigKPaGxoJdrAE1lhh7QcUuKrbfRElsmGKJPVGj\/jYUDWABsWA0GmvEij92IvaGDVQUEKwI\/vOem4G7yy7sLrdMeUi+OzNnZs75vuesd989tdVP\/IMABCAAAQhAAAI5J9BK\/IMABCAAAQhkngABQmDOBBBEc+bDXQhAAAIQgAAEckAAQZSDSiZECOSBADFCAAIQmBcCCKJ5oce7EIAABCAAAQhkggCCKBPVmIcgiBECEIAABCBQOQIIosqxJWcIQAACEIAABFJCIDGCKCW8cBMCEIAABCAAgQwSQBBlsFIJCQIQgAAEEksAxxJKAEGU0IrBLQhAAAIQgAAEqkcAQVQ91pQEAQjkgQAxQgACqSSAIEplteE0BCAAAQhAAALlJIAgKidN8soDAWKEAAQgAIEMEkAQZbBSCQkCEIAABCAAgeYRQBDV58U1BCAAAQhAAAK5I4Agyl2VEzAEIAABCEBAgkFdAgiiujy4ggAEIAABCEAghwQQRDms9CyHvMoqq6jUSmN1eul1fB6n+9iQ+Tmn+9iYxfd9bMji93wvPp\/TsaHnnFZq9d+f0z0\/G9\/3eWxxmo9xWv3jnO7Vf9bXfj42X9vi6\/jotNjitPrH+L6P8T2fN9f8bmPv+J6tsftO932bz1tic3t3bvfjMv1cYxY\/U\/dYnqu4zDnlFj8TH+Nn4+v6x8bux+kcIVALAgiiWlCnzIoQ8Jfuu+++q1JzWnMKK303Po\/fbyyv+unxe6XH+s\/EedY\/+jlbQ+ml+fm89DmfOy02X9fPo\/61n4mf99HXpc\/42laa1pRz5+Xn4qPz8HmpOc3PxFZ6Lz6P7\/nZOM3ncfrcjn7WNrfn5nTf77ek7Pp5Op\/6ab5uLN336lvsh4++52Nsvq6E2b+4DJ83VIbT42fio9P8bHxdenS6zc+Upvvcab6HQaAWBBBEtaBOmWUn4C9Sf6HWz9hpvlc\/PanX9tfWFP\/iZxxf\/XfqXzf0TPx+fPQ7fq702mnxdUuOzq+hPJzme3PL08\/42fg5nzvN1z42ZL5n87M2nzdkfrc59\/2s32kor7SmOZ6GzPE43TH73OZzp\/m8peb3nU9L3+c9CFSSAIKoknTJOxEEyvUF7Hz8hV4alK+dXppWifOmlGFfYquED+XOszSm2G8fm1qO32\/Imvp+OZ+L\/fYxttL87afTS9N87fTStHk5d36lFuflNJ\/7GJuvbS6\/IfO9pprfb+qzpc+19L3SPDiHQDkJIIjKSbOseZFZJQjEvxBKj6XllKb7vPReU8\/9Xn0r15d\/ab6leTrd17H5OvbX506Prxs7+rnG7lU63f7FVg0\/XIbLK2dccZ7O1+brcuY\/t7xcZqmVlu\/zxu7NLd+m3ncZsbms+u\/5XmPpvmdr6H79fLiGQKUIIIgqRZZ8E0PAX7SxM\/7CrW\/xPR\/ndM\/3m2L18\/B1qQ9NyaOxZ5xXbKV5Oq2hd\/xMY\/ec7vux+bqhPCqV5nKdd\/1yfR3f8\/3GzM80ZI09H6f7HZcRX5frWIk8m+ubY4ut9N3GfIufrX8sfbep5y4jNudX6feamj\/PpYBAQlxEECWkInAjHQT8hR9\/2fvo62p47rJaWo7fjc15+NxHm\/2Pzddpstjv+semxGAGsfl5n\/tYSbOfcTk++rqc5cV5Ol9bU\/L2cw1ZU96Nn3G58Xlzji19rzll8CwEmkMAQdQcWjybWAL+Um\/oC9ZpvpdYx8vgmONznA1l5Xul5md87WP9d3wd3\/P9cpjzc77183Ka7znd5z7G5uv4no++buhenNbco\/MsNb\/vax9LzWnlLrs0\/6SflzH+sBSG80t6zPiXbwIIonzXf6ai9xeuf4GVmtOaE2Tpu\/F5\/fedp+\/5WP+er32vvpU+W\/+er\/3enMzv+7lSc1r8js8buxc\/U\/\/Yknfq59HQtf1wenysX47TneZnbD53Wmy+dnpsvm7sXvxMOY8uK86v3GXH+fkYl1Guo\/O077GVI9\/SPH1emqfL8bXTfV5qTvO9OZmfKX3H506b0zvcg0AlCSCIKkmXvKtOwF+opVbqgNNLr+PzON3HhszPOd3H2Bq7dnpDVvrenO6XPhefx8f678Xp8bH0fpxW\/+hnStN8HVtpeum575dez3ZeL8HPxxbfiq\/jY5weH+N0H+O00qPTbaVpTT2f23v17zd0XT+tftkN3Y\/T4mP8ztyu4+fmdKyfR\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\/Lw0eXLR+\/aR995W6dZMWXVRaeWXpwQfrBnL00VKr6NvmyivrpnMFAQhAICkEoq+o4AofEIAABAKBCRMmaOTIkRo69OFgf\/yj1KuXtOGG0iKLSG7xsfg59FDJduGF0m23FUXS119Lyy0nffddyGrmx3zzSVddJZ19tvTFFzOTOYEABCCQGAIIosRUBY5AoDoEvovUypgxYyIRc1uwCyNFc3TUhLP99ttr6aWX1hJLLKEttthCv\/\/9r4Ode67CGKAXXyx2hXXsKG20UXFKvafVn3qqNGiQ9Nxz0ldfSR9+2PC0+k02kfbeW7r66urESSkQaJgAqRBomACCqGEupEIgMwSefPJJbbnllurRo4c6d+6sBRdcUGuvvXbUzbVvsH5Rn9e1116rhx9+WOPHj1f79u218cYbq3v3zYKdcYZ0883FQdHuLvvyy6L48UBp2wUXSIccUhRJbkGaE7jzz5dat57TE9yDAAQgUBsCCKLacKdUCECgQgTIFgIQgEBLCCCIWkKNdyCQIgJHHXWU3Epk++yzz9SmTRutssoq2mWXXYKdGvV59e\/fXw899JDeeecdTYyagUaNGqXBgwcGO\/PMYhdY1GikDh2aHvjvfifZdthh1jvubrv\/fumEE6Sffiraxx\/Pus8ZBCAAgVoRQBDVijzltpAArzWVwBtvvCHb66+\/HkTQbbfdpg8\/\/FAeQ2Thc88998h2QdTnZdG03XbbBaFUKBSaWsQcn9t8c8nWpUvdxzw4e511pP33L9qmmyrqqqv7DFcQgAAEqk0AQVRt4pQHgSoRuO6662T7KWqKOfjgg7X33ntrOU8Bq1L5cyrG44jGjy8KIbcQ9ewp\/fDDnN7gHgQgAIHKEkicIKpsuOQOgXwQ+CFSF4MHD466vAaHgI888shwrPWHu8s8KHv++aVbby2aNdrTT0snd9XObQAAEABJREFUn1xr7ygfAhDIMwEEUZ5rn9gzS+COO+7Q559\/HmzdddcNs8Yc7CmnnKJjjjlG7733ni+ratdfL+28s3TAAZJXtO7cWbLdfruiLj3p8sulgQOr6hKFQaCWBCg7YQQQRAmrENyBQDkIuKsszscCyOdff\/21PHja9s033zipqvbLX0qdOkkPPCCdfvqsoj2G6LLLitfHHquwCnbxik8IQAAC1SOAIKoea0qCQFUIeMD0iBEjtNBCCwXb36OXo5KHDBmir776St27d1fXrl2jlOr+f\/nlpaFDJXeXnXee5JYhm704+mipT5\/iCtceTzRhglNTbrgPAQikikCrVHmLsxCAAAQgAAEIQKACBBBEFYBKlrkgkNggveq0Z5a5ZcjWoUOH4GvcjVbLAda\/+IXk1ap\/+kk6\/PCivfpqcE9XXCF5e4+xY4vT8adPl2zFu3xCAAIQqCwBBFFl+ZI7BKpKwLPLBg4cGMq08LH5YvTo0fJiixZHnn7vtFrZSScpbBY7ZYpk22svafLk4sBqd6EtuaT08MPSGWcUrVZ+Ui4EIJAvAgiixuqbdAikkMBdd90lr0a9zjrraNNNNw3mMNxq5OMhhxwSxhX5vJbmGWdrry3Z3nhDOvRQya1G9ccZeazRffeNq6WrlA0BCOSEAIIoJxVNmPkgEHeLeeXpOOJvv\/1Wt9xyS7g83P1U4ay2HwsvLA0fXrQOHaR\/\/EO68MKiT+5Wu\/DC6ere\/cZg+++\/hrzadvEunxCAQLkJkF+RAIKoyIFPCKSewDvvSN98c0PUKnSKDjrooJnxDB06NOxPtvnmm2u99dabmV7rk1VXlWw33ii1ir6Jrr12mh555Kng1u9+N5+WWebeYJ4Zt8cee0TdalG\/WrjLBwQgAIHyE4i+hsqfKTlCAALVJzBggPT008trzTUvlMcKxR7ErUbxeKI4PSnHXXaR\/vrXcZFoW129eu2u999\/P7h2fdSvZls76lfznmyHRv1qHiwebvLRDAI8CgEINIUAgqgplHgGAgkn8OOP0uDiLh2Kd+l45ZVXZBs5cqTat28fiY1eiY2ib9\/OUfdYV33xxRdya5AXjlw46lezDY\/61izw\/hH1q10Y96slLJJp06YlzCPcgQAEmksAQdRcYjwPgYQRwB0IQAACEJh3AgiieWdIDhCoOYGo8USffKKou0zaYouiO9df31W2TTYZr+OPvz4Rs8uKns3+2apVqzDwe4011tDLL7+s0kHhq666qm688Ub5mT\/84Q\/617\/+NXsGFU6ZOHGinn\/+ed12221yK9XRRx+tZZddNtj888+v9ddfX17yoMJukD0EIFBBAgiiCsItT9bkAoG5E7juuuIz0e\/pcPLtt4q60ArBRo3qrD337BnSk\/yxyCKLyN1jPt5888268sorg9nnXXbZRX\/60580Y8aMMGD83XffdXLZ7Pvvv9eYMWPqCJ7tt99etmWWWUaLLbaYunXrpn333Vf9+vWTlzH4JFKgtunTp+vVV19NdJdk2UCREQQyTKBVhmMjNAjkgsAHHxQXMmzbVjr44GLIUUOGvvxSwbz68wYbFNOT\/rlG1ELkhSULhYJ++9vfBnv88ceD22eccUYk7PaMYvpSe+21lzzOyBZuzuXDrTcWUQ8\/\/LAuu+wyuYXHYsfWpUsXLbjggvLg7VLB42dt48aNU9sI7lprraV99tlHp556atgk9\/bbb5fNfrmVyGOchg0bJv5BAAItJFDj1xBENa4AiofAvBK49triFhfR7+qoJaOYW9xi5Kt4kLXP02AWOxZDHqhss0j5+OOPVSgUNGjQIFk0xd1qcdean4sFj1tv3Iqz6667yhYLHh8tgPr27RtaeCx2bH5vgQUW0CqrrKLtttsu6l48Pgiehx56SLZ33nkniC+3IFnwXHDBBaFLr2fPnrKdeeaZuuiii+QZcEcccUQYyC7+QQACqSOAIEpdleEwBIoEPLPMNnBg8ToWPq+\/Lj31lNSuXdF69SreT9PnX\/7yF\/3yl78M9umnn4aWGbfyuDvNosSzz9ytZnOX1kILLaRY8Lj1x+N8\/vnPf8pmweMWHAup3XbbTSeeeKKuueYaPfLII8E+iJrYvvvuO1n4WAC5BclCy+LIZqFUKBTmiO+EE05Q7969NXXq1NB6NWnSpDk+n9ObhA2BRBNAECW6enAOAo0TiH7fR7\/wpajxRKuvLnXvXny2f\/\/iNhhem9G2yCLF9DR9zjfffPJAatvyyy8fBlq\/+OKLIQRvS+KuK4\/rsblL68dIGS699NKhhcdixq04Fk42Lz3w9ddf67XXXpO7tdyaY9G0zTbbyOb8C4U5C55QcMmH8\/O6TjYLKd+6+uqrtdFGG+mtt96St0jxeCeb72EQgEDyCSCIkl9HeAiBBgm4W8zmm0cdpahLSfr+e+mmmxT+ucXIFi6q8VHmMpZccknZ7rzzzqjF6yl5b7a4iOeeey6MJfryyy91+eWXR3F\/Lw9wdgtP\/0gRepyPRZOta9eucgtR\/G45jqeffroGDBgQzF18FkgeZ3THHXeoU6dOuueee3TuuecGK0d55AEBCFSeAIKo8owpAQIQgAAEIACBhBNAECW8ghLkHq4kiMCHH0oPPFC01q1nzS67\/XZpwgSpWzdpww2LliC3W+SKp7t7nZ\/45aeeeioMXO7cubNsxxxzjFobQvxAFY5nnXWWPOvMNnr0aPXp0yeUuuKKK2rIkCFyl58HW9vuu+++cI8PCEAg2QQQRMmuH7yDQIMEZsyQDj20aIccIi2xRPGxuAstzV1lxUga\/4z3Zjv88MNl8wyxxp+uzJ127drJXXk2b4viDXT\/9re\/hcI8ENuCyeOHbN5o9+233w73+IAABJJLYJYgSq6PeAaB3BN48EHp7rtnYYgaInT88Qp2wAHF9HfekbxkT\/S7WvvvX0zL2ufkyZPD4omFQiGIIQuiWsW4+uqryzZo0CAVCgWdcsopGjFiRHDn97\/\/vfbee+9gXuU6HmcUbvIBAQgkkgCCKJHVglMQqEvgmmukPfeUnnlmVvr990u2G24opnXpIv3f\/0lXXSWlcWZZMYo5f3rWmRdjdCuMt\/SwzfmNyt\/dfffdw2KNnunWq1cvffTRR0Eg3RBVjM3dav\/5z3\/kGWmV94YSmkKAZyDQEAEEUUNUSINAAgn06CEdd5w0fXrjzm288azxRI0\/ld47119\/fXA+aeLCM8p23HFHffbZZ2GxRm8F4jWTbO5WW3TRRcPYoksvvTT4zwcEIJA8Agii5NUJHkGgQQLuGltoIenKKxu8nfnEZ6LmsZdeeilMa\/cCi40HXP07rVq10k033RRWux41alTUlRn1Z\/7XDXerDR48OLQanXzyyTO71f57mwMEIJAQAgiihFQEbkCgKQQ8bveMM4qLMTbl+Sw9UzqYuk2bNokLzYtEujXIq2Z7+5B4nSI76m41jzEq7VZzOgYBCCSHAIIoOXWBJ00kwGMQgAAEIACBchNAEJWbKPlBoIIEvL6QZ5CdckoFC0lg1lOmTJG34SgUCvIGqgl0Mbi03nrrhY1jffHrX\/9aNneh+fq8887Tr371qzDOyDPQPM7I5nsYBCBQewIJFES1h4IHEEgygXPPlR55RGHG2TMls86S7PO8+ubxOVOnTtUvfvEL\/exnP5vX7Cr6\/oEHHqjjjjsubCdiwWPx48HWHmd08803h3FG\/\/d\/\/6cTTjghWEWdIXMIQKDJBBBETUbFgxBIBoGOHaULL5Tuuku6665k+FRpLzwex2UkbXaZfWrIvEjjlltuKduHH36o\/fbbTx4\/VDrOyHuu2eLYGsqHtIwTILxEEUAQJao6cAYCDRNYeGGpdByxV6fefnvJ5nsNv5WN1GeffVYvvPCCFl98ce3pxZhSEJZXz3YXn23ZZZfVo48+qn79+gXP3a1mIRQuoo\/SbrXokv9DAAI1IoAgqhF4ioVAcwjceGNxm474nUJB8urVNi\/a+O670oAB8d1sHePZZb17945EYfJmlzVGu3PnzmGvtdtuuy3stXbxxRfr1ltvDY97Ow93q9lKu9XCTT4gAIGaEEAQ1QQ7hUKgfAQmTZI23VQ6+mgpS\/uIesyQzfuEmVYtt+lw+S21zTffXBZDft8Dwl955RWfyt1qth49eqi0Wy3c5AMCEKg6AQRR1ZFTYGYIJCSQDh2k3\/5WmjFDOvBA6e23E+LYPLrhAcg2zzDbaqut5C0w5jHLmr3ubrHDDjtMX3\/9tXbddVd98cUXcrearaFutZo5SsEQyDEBBFGOK5\/QIQABCEAAAhAoEkAQFTk09EkaBFJD4LTTpL33liZNkvbaS1FLRGpcb9RRjx2y+YG0zC6zr43ZVVddpY022kjvv\/++DjjgAE2fPj3YUkstpYbGGTWWD+kQgEBlCCCIKsOVXCFQVQIeZP33vyvqVpL+8x+pT5+qFl\/2wl5++WU9\/\/zzwTy7rGfPnmUvo9oZtm3bVnfccUfYi+3BBx\/U2WefHcx+lI4z8uDxu+66y8kYBKpEgGJMAEFkChgEMkCgXTvpzjul9u2loUMl73tmS2No13jq3H8dP\/jgg2Ux8d\/LVB9WXHHFqG6Gar755tOf\/\/znYMOHDw8xeZzR1ltvre+++06HHHKIJk+eHCzc5AMCEKg4AQRRxRFTAASqR2D11aVBgyS3GHl7D9uIEUrVPw88vuWWW2b63CftzV0zIymebLvttjNbhpzy1ltv+RDMG8D6xAymTZsmm6\/n1XgfAhCYO4FWc3+EJyAAgTQR2H13yWsA\/vijZOvVS\/roo\/REMGTIEH311Vfq3r17sK5du6bH+SZ66kUan376adliEeRXR4wY4YMcc6dOnUL3WkjgAwIQqDgBBFHFEVMABCpNYPb8zzlH2nHHon32meQhON9\/P\/tzSUwpHUidhcHUDTEuFArabLPNgsX3vbWHlxnw9RVXXOEDBgEIVJEAgqiKsCkKAtUi0Cr6L9urW9tWWkkaO\/YTnXHGxdUqfo7leA2eZ555JmzH4S05Sh8ePXq0Ro0apQ4dOsibotpK72f5\/N5779XHH3+s1aN+Ty\/WmOVYiQ0CSSQQfW0m0S18KiXAOQQgAAEIQAAClSWAIKosX3KHQM0ILL64ZBs+\/Ae1adNdF154kgZUYcMz7801ZsyYsLaO19e58MILdfTRR2v77bfXMsssE8bFeJr5OVG\/nq0U0LXXXhsuPctqoYUWki0k5OCjtKuwUCjkIGJChMBsBGqagCCqKX4Kh0DlCay\/fmudd97ZoaD\/+Z\/\/0VNPPRXOW\/rx7bffyl1bXlPHdsEFF8h7dG255ZbyIoNt27bV2muvrX333TeYBxBb6Dz88MMaN26c2rdvr27duulnP\/tZsNgP5xvPLkvrvmVxLM09fvTRR7r\/\/vvDJrAWg819n+chAIF5J4AgmneG5ACBxBM48MAD5XVuPI17n332CcKkMaf9zLvvvisLGJvFzAknnBBaeLp06aJ27dppvfXWm+2olmcAABAASURBVDnG57TTTtMNN9ygJ554Qp9++mn4pb7KKqtou+22C3b88cerf\/\/+euihh\/TOO+9o4sSJevbZZ2UhZdN\/\/3kTV99z65Hz\/29yLg5uufPK1V6AcokllshuzEQGgQQTQBAluHJwDQLlJHDJJZfIrThupbEosvCxlZbh2U0LLrigLHzcxWVzd9fll18eBJKF0vzzz6811lhDu+22W7ATTzxRXkjxkUce0QcffBAWFrTwsQCyXXbZZTrqqKOCOLJQKhTqdgd581YPrr744uKg76zOLCvlXHo+Y8YMDRw4MCTlLfYQNB8QSAgBBFFCKgI3IFBpAqU7q7vbrF+\/frKVltu5c+ewv9bSSy8dBIxbeSxm3JLjXdlfeeUVffPNN3rttdf0j3\/8I9hFF10Uxghts802Wn755VUo1BU8P\/zwgyyk3NpkcWSBZaFl0WVzF5r3+LJQc+vTJptsUupS5s\/vu+8+jR07NohQr1Sd+YAJEAIJJYAgSmjF4BYEKkHAgscDnVu3bi23GNkGDx48s6jdd99dHhT9ySefhC4ut\/C4u+vUU0+VW5W8YKC3nZj5QnTiVqY33nhD\/\/znP0Oexx57bBBT3qbC5jFFFj4WQX379pW74CyOLJJsvr\/uuuuGrripU6eGbSs8nijKOhf\/jwdTWygWCnXFZC4AECQEEkIAQZSQikiFGziZCQIeo2MhFAdzzDHH6MUXXwyXFkq2cFHyYYFkEWMx41YlD5i2OLJ5JtgaURfarrvuqvrdZ+5Ccxebu8ri1qZLL700iC13q9ksgl5++WXZVl111bA+kVulSorP5KlbxGxuITLzQw89NJNxEhQE0kIAQZSWmsJPCEAAAhCAAAQqRqBUEFWsEDKGAASSReC4446Tp7bb3D21xx57hPFAbgE6+eST5eu11lpLtjZt2mjZZZcNs8zcreN1hdzt9uqrr8r2008\/yS1AO+ywQ5jJ9r\/\/+7\/yFHK3\/ticv49x95tnrLm1yO\/YWnlZ7QhPhw4ddOedd2rhhRfWTTfdpKuuuipYdCuT\/3dXmc1bdpj3kksumck4CQoCaSGAIEpLTeEnBMpMwDPKbO728nYa\/qVsweNB0h4w7YHTNg+K7tixozzw+eCDD1Y8wPq5556TzRuxWvBYBFkMeXq\/xZHFjq3+mKM5hbHOOuvMXDzS441sns4\/p3fSeM8zy7xUgc3+M7vMFKpplAWB2QkgiGZnQgoEckHA0+ttHtD89ddfa6WVVgqtRueff75uv\/32MKbH43o8q+zLL78M4scDsOMB1hZINo8hKiew\/fbbT7\/73e\/kwdo2j1fyHl\/lLKPWeT3wwANhZplnl1k0brPNNrV2ifIhkHsCCKLc\/wgAIK8EPJjZ5tlhZuDNRa+\/\/nr169dPXiDQQslm0eT71TR3y3kKum38+PFhhptbqprqQ9Kfc1dZ7KNbh+JuwziNIwQgUH0CCKLqM6dECCSCgLfJsHlhxK222iqMF0qEY5ETnpl26623yrbccstp5MiROumkk6I76f+\/BZ5FqGO0Mbss\/XVKBNkggCDKRj3mLArCLQcBt1LYnJdbKXxMknmQse3uu++WW6k8Punvf\/97klxskS9uhXNXoNd8snkRzBZlxEsQgEBZCSCIyoqTzCCQDgIeG+QB0TbP7tprr70S6\/gGG2wQtgaxg96c9vnnn\/dpKs0z8mJRZxFqS2UgOA2BDBJIpCDKIGdCggAEIAABCEAgwQQQRAmuHFyDQKUIeDPWOO\/evXuHLqn4OonHQw45RG5N+e6778KA7wkTJiTRzbn69OCDD8pLFKy88sphXSdvZzLXl3ggywSILUEEEEQJqgxcgUA1CHiKvQdTx2X16dMnPk308corr9TPf\/7zMF3dU\/OnT58uW6KdrudcPGbriCOOkGeW2eo9wiUEIFAjAgiiGoGn2OoTmDx5clhLZ+DAgfK6LzvttJNso0ePrr4zNSxxyJAh8mKK3bt3l80LM9bQnSYXvcACC8grZHsQ8iOPPKI\/\/elPwZqcQS0eLCnz008\/lQeIe2bZYYcdVnKHUwhAIAkEEERJqAV8KAsBr1Pz7rvv6p577pHXsfGqyzZ3S3Tp0kVebXnjjTeWfxk9+uij+te\/\/hVss80208SJE8viQxoyiVsp3AVlS4PPsY8WQxZFFkdeMdvm6\/h+ko8eTO3ZZd4Ed5lllkmyq\/gGgVwSQBDlstrTGbQFj7eS8LYS3l7CYsfm1p7ll19e3nPLwme33XYLiwt6Xy6bd2m3UPKKyuuvv35Y5M\/r7viXqs17bf3mN79pCZTUvePWsFGjRskzy\/bee2\/Z0haEu80shDxjy+b92MaMGVPTMDy26ZVXXtHw4cN18cUXz+aL\/WSbjtmwkACBRBFAECWqOnDmk08+kQWMhYxXTLZ56wZ361jQeLNR77nlDUj9jM2tPR999JEsbrwNgjcOPeqoo3TppZcG86aiHsjqbqIXX3xRw4YN04gRI+Tp27ZFF11UN998s7yvV9Zr4M47P4iE46LynmTmaUtjzN7awwOtbV5t28sGuEu0UrG4ZceiuvRn0y09Novwdu3ayfuw2Q8vIPn555\/XccVdfG+99ZYs3H\/5y1\/WuccFBCCQDAIIojnVA\/cqQsC\/WNxV4\/E7Nv9SWWONNdS6dWstu+yyYfaNW37c7WVzl8irr76qQqGgVVddVTvuuKNOOOGEIGAsYrwvlPP0X+kWPhZA\/fv3D8\/4OQskC6X6A1j9C8zmMUWFQiHsn\/X4448rq\/+++Ua67LJdtPDCE3X00X9MfZieKWfzOkVvvvmmvOKzW2JaEpgHZ7\/33nvyLDAP3vbPjX82bauttposHC183P0a\/2x6tWmbf\/bmm28+rb766tpll13Cz9GMGTPquBF3U3oAu5+tc5MLCEAgEQQQRImoBpyAAAQgAAEI1I4AJUsIIn4Kqk5g55131oABA8KAZg9s9l\/Zb7zxhtwt4YHPHiPiLi+PE7G5i8srKrvLy90O9913ny6NusOOO+442dwF4XVd6rcANRaYW5KefPLJmbf33HPP8Fe9y3f33McffzzzXpZObr1VmjRJUUtGK3XtumTqQ\/N2HrY777xTiy++uDy27Pzzz280Lg+cdxfp4MGDFXfFur67desmd5u6FXGHHXbQr3\/9a11++eUzfz7ffvtt\/fjjj\/KAbrc2xj+b\/rm0eeyQlzJ4\/fXXw4B+jyHq3LnzTD+8ZpJ9c8tQ7969Z6ZzAgEIJIsAgihZ9ZF5b9y9YPHjQP3Lx+ZfaP\/5z3\/kwc1ffvmlLFbc5XXqqafKts8++2ijjTYqy+KB\/sXVo0cPWUS98MILstkXd805zVOjPdDYA7idniW77rpiNEceWTxm5XOllVaSlxKw4PBUfIvs+rFZlCy22GKy+HHXmuvbXbE2i6Rvov5Ei3H\/nHl8VSzELXgsxv1z4\/FtcXds\/HPpn02Pb\/NU+rhMC2t34d17772yedD3999\/H5Z4WGGFFeLHqnykOAhAYG4EEERzI8T9shK46aab5HEeFkL333+\/bG6hWXvttdW2bduyltVQZgsvvHAQVxZfLtfmAbD+ZerFCt3S9Mwzz4QWo4beT2vaa69JI0dK7dtL++6b1iga99tjeyyGPHbnwAMPlIV36dOdOnWKWsZWD+suHXbYYTrvvPPCmkYWRC+99JIseCzGLX7cglQqeCySPIaoND+3Nlm42zywP25xsuBya1M8nshjirwMhFuMqvHzXeoj5xCAQPMIIIiax4un54GAf1nFU489S2wespqnV71ruhck\/OCDD2Tbf\/\/9w4rH7na54447QkuUB9baV9s8FVall+dWzDXXFJ846CAp0oTFi4x9nn766fIsL4sVH93qY4vDdJfWE088IdfpaaedFpYccGvgeuutFwZNx8\/56G5Tz0S0eUD0KaecIotntwZZ2Li1yS2NtniQtcWVW5vcQmRh7RZHm3354osvdPvtt4cZjs4fgwAEkkcAQZS8OsmsR24NGjt2rDxW4xe\/+MXMOP0Lx3+Vu9VmZmIFTzw9310hHhNi85ToP\/6xOOvKM5bcXefiPT7J5lYDX6fVvv1WihrmgvtHHBEOmfwoFAoaOHCg1lxzTb388sth7zPPZmwoWIsmixebhYy70DyFP27hWW655eSfUZvHDP31r3\/VXXfdJc92dPdX3L3m1qPSLjb\/rHism1uoPPvRZpF9ySWXhJZRd595zFFDPpEGAQjUlgCCqLb8m1h6Nh6z8HEk\/iXlAdAeqGo744wz5HEdXiPI96thFkL+i93m6f7+hWiR5LL9C86\/BD342tazZ0+5W8330mi33SZ9+aW0ySbSBhukMYKm+7zIIovIY9J8dBeoza06rk93pW0SQbCYcQuPxY\/NA6vd5XXjjTeGtammTJmiJZZYIuyb5gH+pV1s9bvXLIAs5uMuNguk+t1r9t4Lfzofd825xWjSpElOxiAAgQQRQBAlqDKy7Mr48ePDAFMPPrX4caz+i9s2bty48Ff9Flts4eSqmcuzWQx5XJM33IxXPPb6Ru5Ws5V2q1XNuTIWlNXB1I0hWmONNXTMMcfMvO1WHYtxi6Nnn31WFiMdOnQIY8ksYDww2oLGLYMeNO2f1c8++ywM7vcYodIutoa612YWNJeTq666KpTpmZIW3e5Cts3lNW5DIF8EahgtgqiG8CkaAhCAAAQgAIFkEEAQJaMeMu\/F9ddfH9YZ2mOPPcJ6Lg7Yf7XbfF76F72vq2l9+\/YNXXalW0DE44zcjebutdJxRtX0bV7Kev11yfbUU1K7dlKvXvOSW7re\/ctf\/qITTzwxmMcUeX87b676VATDrT8eQ+TuLpvr2NPs3a3mdYY8I6wS0XowtscTecab194655xzZKtEWQnOE9cgkFgCCKLEVk12HHN3lH8ZOSKPH\/LR2yR4XyibF9c7yNOffKNGdvXVV2vDDTeU14\/x4Fr7bCFka2icUY3cbFax114r2X76STLeRRZp1uupf\/iiiy6SzV1mXhixd+\/echepxwfVKrgVV1xx5ppJZ511lmxeq6hW\/lAuBCAwiwCCaBYLzipEwPtDeY+xlVdeWf4L3MV4pWqPn7B5DIcHuTq9VmZR5r\/ePfX+7rvvDuvUxL74l2hD44zi+0k8WgQ9+KBks399+vizCkYRcyXg\/wb+\/Oc\/yz\/7Nv8x4NWw5\/oiD0AAAhUlgCCqKF4yN4G4W8yDluPZZQMHDvStYHGrUbio4Ufpisde08ZbhNjsUkPdak5PqhUK0osvFu3++6WNNkqqp\/n0y+sgeV0j26RJk8KaSF9\/\/WM+YRA1BBJCAEGUkIpIiRvNctPbYNjc4uLZZZ527Ay8cq+3QfBsIJunNjs9CeYVj70MQPyXu\/96d+uWfWuoW81da75Xa7v3XmmxxSSLn9iXL76QbPvvr6g1Qrr5ZulXv4rv1j363bfeqpvGVeUIFAoFebq+rVu3TbXggn9Snz7zV65AcoYABOZKAEE0V0Q80FKpRoMKAAAQAElEQVQCHjdk88q9u+66q5ZZZpmQVdxi5BV+bYVC1JwR7iTjw4s0eu0hD7y1ed0Yr3jcULeat4BIgtc\/\/FD04te\/lrwQo69mzCgKoYkTfSVNmyZ9803xvP7nlCnFZ+unc105Au3atZNt8OCRGjOmp4YOlf72t8qVR84QgMCcCdQVRHN+lrsQgAAEIAABCEAgkwQQRJms1toH5a4kL2hnszfxOKEPP\/xQHmTdpk0beeVgm+8nyQqFgtyy5enattGjR4dtIOxj\/XFG8Vgj36u1de0qrbuudO65tfaE8ptDYM01C7rxRin6sdMpp0gjRoh\/VSBAERCoTwBBVJ8I12Uh4HV7vCKvbfnll5c3uXTG7i6bPn16GETq6c82pyfNvPXD8OHDZVt00UXlVY4vu+yy4GbpOKN4rFE8zig8UKUPd5PZvC1HXORFF0n\/+7\/Sa6\/FKXWP48dL\/fvPbu5eq\/skV9UksPvuUr9+0o8\/KvpvQ3r\/\/WqWTlkQgIAJIIhMASs7AQufONM+ffpovvnmi77sfww7jTs9bjHyeVJt9dVXl23QoEHRX+8FnXTSSXrssceCu\/E4o3isUTzOKNws88cnn0gPP1xcU8i\/NPfdV3JrkHettx177KwCV1lF+t3vpOOOm5VWeubxRe+8I9W30meycZ6+KM45R9pxR4WB8HvtpTAWzPWVvkjwGALpJIAgSme9JdrrCRMmyAvhWQTZevfuHfz1AnQff\/xxEBlbbrllSEvDxx577KGTTz45CLpevXrpo48+CgLJ3Wq2+t1qTY3J3Yo2dyP++9\/\/1oAB30WiS3JrwZprSlGvYrBll5W23146+mjpwgslb9b66quS1xqy1R8ofeqpUtQzqdtvV7BSf1ZeWfrLX2a3VnwTlGKqybnrwDMBLWq9ZIK3Y7PVxBkKhUAOCfA1mMNKr3TIFgnff\/+9dt5552ArrLBCKDJuNXLrUKEwbzPLQoZV\/Dj\/\/PO1ww47yMsIeCFJx+duNVtD3Wqlrnmm2vPPPx8Jmdt05plnat+oiadbt25q3759MPPZdtttddFFr+vii6W771bYcsPdYbaOHYvrCB18sHTBBdKwYdJzz0lffVW0e+4pLU1q21ah2+zPf5Zsde9ylWQCrus775QWWkgaPLho112XHI\/98+dxatHfPHWc8nIPPXvWSeICAqkjgCBKXZUl32ELIntp4WPzuVtV7o++NVu3bi1vjeG0NJkXlPQ4Iq+2\/cwzz6hv374z3Xe3mlfeLhSK3WoeL7XxxhurQ4cOwbwKtwWQhdBZZ50VhJEF0pQpU2Tz3lk9evTQnntOU6S7QqvOyy8rTJF364\/HCFkA+RekW3\/22acokPxL0zbTkZITrze01VaSrSSZ0xQQWG+9Yvdo7Kq7P596Kr6q\/vHrr6WXXpKmT5f8s\/jee5J\/Dks98TPu2i1N4xwCaSOQUEGUNoz4GxN49NFH9dprr2m55ZbTjjvuGMz3LBg8mNpjbpI6kNp+zsksbG6L+qvaRk0w11xzjUaNGhXM77jVaJdddpFje+ihh6IWnOc0efLkYB2jP\/s32mgj+ZlTo98k\/fv31xNPPKFJkyYFGz9+vB5\/\/PFIDG0cBtb6L23\/Fb7ggpLN+c\/NNthAUbde3ac8uNoWFRd18Uk\/\/7lm+0UWv+FnlloqvuJYawIHHih5TSmb14\/abz9p6tTKeOX833131ji1E04odtF26SLZFl1U8s\/X2LHF8u3bv\/6l6Ge4aMVUPiGQfgIIovTXIRFAAAIQgEBaCeB3YgggiBJTFdlwJB4n5H3LPKDa5qnpAwcODAHGXWjhIoUfbum59tprNWTIEG2yySbB4jC++OILjRs3To595MiR8uBy25dRP8NzUZ\/XsGHDdMEFF+ioo45S9+7dw\/ghjyOK35+X40orSbvtVjcHLwxui4oLLUSrrSbtvHPdZ+Krww9X5E98xTEJBC65RLL98pdS1NOqdu1a5pWn8r\/9tuRWHa8c4VanHXaQPHjb5lZItwTFA\/cvv7zYWuRWI9sCC0hrraWotbNYvluMzjtP8uxGm1uYinf4hEC6CSCI0l1\/ifLegsADjD3eJt63zA56g9SxUXt7l+hbd+utt3ZSqu3ggw\/Wfu7DKInC3YRPP\/10JCray+sVbbbZZlp88cWDlTzGaf4ItDhiCxHbAw9IFqzu1jzzzNmze\/BB6frrJY8zuvrq4rILUe+tVl9dwTzOzGJ4p52kvn2lK6+U\/I7HAtkKBWlO9z2ObcyYYrdZXPqhh0odOkgdOiiItjidIwTSTABBlObaS5jvgwYN0nfffRfGDa244oozvYtbjdwyUihE374z72TnxGOKHI1X3l7YiwP5AoNAGQl4Laqzz559KQUPwP\/3v6XTT5f+538U9kPzZr9vvinZ3ILTsWNxDJlbC6NGypkzFaOGyzBb0c\/5He+l5jzcWrTSStJKK0leDqB+GP7P2MLK5vyihtH6j3ANgdQRQBClrsqS6\/D1\/jM1ci\/uFnP3kc0tRJ5d1rt37+huxv4fhWMReNNNN0VnkhehDCd8QKACBNww2bdvcbmF+tnvuqt\/\/hTWqvLU\/VdekWzR3yhhdtiTTxZXKD\/1VCmeqbjRRnUH7rt7zYt23n9\/cekGD8r\/zW8kz1rs06duiZ4NZ+vdW1FXcN17XEEgjQQQRGmstQT67FlSr776qpZaaint5Lb5yEfPLLP9GH3L7rHHHlpyySWj1Oz93zPPPE7IY4o28HSc7IVIRAkh0L27ZPvTn2Z3qG9fyWsWeT+0PfdUWM3cK5p7gc\/SpydOlCyOrr1WssWrn3frJnl80KqrKmrllY4\/vmhXXCG5227EiNJcZp2z1tUsFpylmwCCaM71x90mEoi7xdxCssACC8gDqW+44YZUbdXRxFBneyyOPW4Zm+0BEiBQRgLery7qndbzzytY\/aw\/\/bQ4HT76zy\/670867TSF\/dHcmuPxRIstJvXoobDyeenq587PrUleR3XbbSWvkm3zYqFe\/NODsnfcsSiWSstcZBFpyJBid53TnYePGATSRgBBlLYaS6C\/77\/\/voYOHSoPpvYMK7vo9YicbvNg6m222cbJmbLXX39dtiejP7fbtWsnb+uRqQAJJpEElltO+sMfJHdl2bx9ix2N\/jNU+\/aKWmkl74xzxBGSzWN87rhDGj1aYX+0qBG30fseQD12bHGWmQdo27w3ngdpe+D1L34h2VxeqVlgHXxwscXJg7k\/\/rj0LufpIICXCCJ+BiAAAQhAAAIQyD0BBFHufwTmHcBFURu+xwl5dtVKK60UMnSL0IgRIzQisr\/97W+h9SjcyNCH1yOyeYNWzy7zvmYZCo9QEkygb19pypSieRNfu+o1p9zC4xllHiztgdM2D6L2lP0nnlBYS8gzwh57TBowoGi+v9de0jrrKOyD57xaYt7aw11nH3wgefC3Z7fZWpIX70CgFgQQRLWgnrEyl19++RDR1KlT5T26fFEoFLTVVlsF29XTX5yYIfPmrp5ZZnNYjB8yBaxaBBZYQHJ3ls1T511u69bS558rzChz2rBhCtPr3WXm6fYejO1B0362EjbffNKtt0ru0ot6keWuNlslyiJPCFSCAIKoElRzlqf35\/LmpW4p2XvvveUFGrOO4I477oh++XwebL311pNXsK5tzJSedQJuwbHYiOO0wLF50PTaaxdTO3QoHmv16Ymkd9+tsAefZ6fZ\/v73WnlDuRBoHgEEUfN48XQjBLxZ6cYbbywPot5\/\/\/3ljVwbeTQTyfHMMgdzrPcv8AkGgQoS8MKLDTW2nntucSZZBYtuVtZeeeKaa2a94oUePYNtVgpnEEgmAQRRMutlNq+SntC2bVvdfvvtWmKJJfTQQw\/pzxlenOTNN9\/UY489Js8ss1kAJr1+8A8C1SRwyCHSkUcWzdPwe\/aUJkyopgeUBYHmE0AQNZ8ZbzRCYIUVVgjT7+eff36dffbZcreSrZHHU5vs1iF3D3o\/M9uilRyYkVpKOJ53At7Ww\/bzn0ueyu+B1h54nXcuxD9XAjV7AEFUM\/TZLNizy86N2vAtGA477DDZXnvttcwE+8MPP2jw4MEhHg+ktoULPiAAgToEPPDbdttt0tJLS488IjW0wnadl7iAQA0JIIhqCJ+iIQABCOSOAAFDIKEEEEQJrZg0u3XyySdr33331ZQpU4Ltueee+uqrr9Ic0kzf77zzTn322Wdad9115b3LbDNvcgIBCMxGwK1DbiVya5GXAPD5bA+RAIEEEEAQJaASsuZCoVDQ9ddfr65duwZ74403dOihh8rdaGmP1eOHHMPR3gTKJ1h9AlxDYDYCHkdkMeRtRg4\/XBozZrZHSIBAzQkgiGpeBdl0wLOvhg8fLlv79u111113yStapznad999V96jbcEFF9QBBxyQ5lDwHQJVJ+BFGj37bOpUyStjT55cXDm76o5QIAQaIYAgagQMyY0QaEbyaqutJtuNN94Ytu447bTT9MADDzQjh2Q9Gm\/T4Wn2HTp0SJZzeAOBFBDw+kQbbii9+aZkcWRzq1EKXMfFHBBAEOWgkmsdorfu+P3vfx8Wa3TLynvvvVdrl5pd\/rRp0+rMLmt2BrwAAQiEFay9vYf3W\/OK1rahQwEDgWQQqC+IkuEVXmSOwFlnnaWddtpJX375ZdRcvpe+\/fbbVMXoLr9x48ZpnXXW0WabbZYq33EWAkkisOqqUtRorD\/+UcF69aqNd9570fbiiy9q2LBh8nIhHuu4yy671MYhSq05AQRRzasgHw60atVK3gi1S5cueumll5S2QcnxYGrWHcrHzytRVpbAzjtLZ59dtGeflbbfXnrhhVllenyR02w\/\/DArvTlnXjPM5rF\/Dz\/8sC677LLwvbN9lKm\/h9q3by+Pb9ww6sPrFamyP0YKzWuM3XvvvWF2bHPK4tlsEEAQZaMeiQICEIAABCAAgXkggCCaB3i82jwCHTt2lNfxWXjhhaMm8xt1zTXXBGteLpV72n9NTpo0abYCPObpkUcekWeXHXTQQbPdJyGZBPAqHQS8x9kTTyhqvZHirT2mTZOiRp1gM2Y0HMePP0q2d98tPnvttVK\/ftKuu0pRQ7R22OEfwdwa5Fahvn37yhMj3FrkVqPWrVvL5m7wvfbaS6eeeqoGDBgQ9in03owNl0pqlgkgiLJcuwmMzQsaxt1Pxx9\/vGxPPvlk1Tz95JNPoi\/Zh8MXY7\/o29PmRSS9ZpKF2u88N7ieN\/Z3RvSt7Ocs6urd5hICEJhHAuuuK7VtK1199ewZff+99OCD0lVXSZGm0U47SautpugPlKJZ\/ES9YEFQXXih9M9\/ShZJ0ppRZmvqZz\/7mTwuyP9tXx0VYEE0duxYffPNN8FGjx4d9l284IILdMQRR2jLLbfUAl5FUvzLGwEEUd5qPAHxetr6CSecIM\/csu2zzz6yUGmea7M\/7YUfP\/zwQ\/373\/9W\/\/79ddJJJwXbfffdteaaa6pNmzZadtll5b8WPYbpPQLJZgAAEABJREFUwujb03bbbbfp1VdfDRl6kGU4iT5+jP78tA0aNCi6khg\/FDDwAYGyEygUpEsvlU4\/XRo3rm720X+G+tWvpOOOky67TPrXv6S331ZoHfI9r4S93XbSUUdJkabRsGHSc8\/5ubWjZ9eWF4a95557dPHFF+uYY47RtttuqxVWWEGFQiFY3dK4yjMBBFGea7+GsXuRxq222kq28ePHy6LIXVZzc2nixIl6\/vnnZRFz5pln6szI3HLTrVs3LbroouGLzl94\/uLzF6Dt7rvv1uuvvy7n7xaen\/\/859GX51HRl+cFwTzD5LnoG9Tbi\/g89sHv2SzWLKi22GKL+BZHCECgzAQ22kjq1Uuq30gb9bAr6tGK\/puV\/vpX6a67FP0BI7nlyBY1+uqhhxT9EaSo20vRd4nkvNziZCuzm2SXYQKJFUQZZk5oEYH5559ft956a7DllltOTz\/9tE455ZTozuz\/v+WWW2TB4xkhiy22WDi3CPJUfpvFkUWSW3c6d+4cmrzd9O0mcNsdd9whN4u7idzT\/t1F5xYkjxmwWYxtFH2DeoxQXLrF029+8xvZnHbwwQfz16RBYBCoIIHzzlPUwis9\/njdQm6\/vSh4okZfRQ2+UYuv1Lp10eo+yRUEWk4AQdRydrw5jwQsXmy3R9927s7ytNiBAwfOlquFjAWPW3DcwmPxYhFjMWOzuHniiSfkAdFubXrsscfC4Ejfs3nApAdOlgoeF+LWJpvz9nTbfv36hU1pLb4WWmih0I3n1iE\/awHmIwYBCFSOQMeOUtSTHVp6KldK4nLGoYQQQBAlpCLy7Mamm26qSy+9NCA49thj9ULpgiRRqgdEjhw5UhMmTAgLO7p7y11bbv2xHXXUUerevXtYUyR6fOb\/P\/vsM9ncIvT3v\/9dXi3bQmr99deXB1C7tclmAeQF2eLxRBZI06dPj\/4CLc5C+e1vfyvPVJmZMScQgEDFCBx6qLTsshXLnowh0CgBBFGjaLgBAQhAoAwEyAICEEgFAQRRKqop+056ELTH\/Xz33XdyF5dbg+Kol1pqqbBdxuKLLx4nhaO7yGxu0fE4IrfwePaYW4u8+aq742w9evTQ4YcfrvPPP1\/unnv55ZfDdFt3v9niLrgzzjhDbnlyC9SUKVP0\/fffB7vkkktCeXxAAALlJ7DCCtIee8zKt1CQrrxSYRB11Pir+eabdY8zCFSSAIKoknTJu1kErrjiCm288cYaO3asPDXfY4dsXkTN02ZjweNp8+7CspixucvLY3w8BsgLrz311FOaPHmyfM8WCx6PJyodb+QB1jYLIAshz1hzl5qfb9euXVN95zkIQGAeCHz9teSZYmPGzMqka9fiIOr+\/SWWBJrFhbPKEmhV2ezJHQJNJ+DVYd2C06lTJz366KNhnI\/H+lj87LbbbooFjxdWs0haZJFFZNtggw3kvYj+8Ic\/aNCgQSodb1QqeOY03qjpXvIkBCBQTgJXXy1FfwvpllvKmSt5QaD5BBBEc2PG\/aoS8IJpXkfIK8V6ar5tlVVW0XbbbRdWtXYLz0MPPaR33nkntAK5JciDsIcOHapzzjlHhxxySIPda+IfBCCQKAKTJkmTJinqxpbcTXbYYeIfBGpKAEFUU\/wUXp+A1\/9x65DHEnkqvc3ixyLI0\/I9o8ziyCKpUChEX6SF+llwDQEIpIDAjTdKtm++kbz1xqqrpsDpjLuY9\/AQRHn\/CUhY\/MOHDw9T5b3n2WabbRZaexLmIu5AAAJlIHDDDZLNWR15pD8xCNSWAIKotvwpvR4Bb6TqJM8W8xGDAATKRSA5+YwcKb30kvTSS1LnzgqrTyfHOzzJKwEEUV5rnrghAAEIQAACEJhJAEE0EwUntSbgmWMeP+QtNg444IBau5O68nEYAmkhcN11szzt3VtMrZ+Fg7MaEmhVw7IpGgJ1CHgNoRkzZmi\/\/faTF1asc5MLCEAgEwQmT5aGDZMKhaIdcYT4B4FEEEAQJaIamuJEtp+ZNm2aBg8eHII8khGWgQMfEMgigZtvlrwY4zbbSLbVVstilMSURgIIojTWWgZ9\/sc\/\/qFx48ZpnXXW0eabb57BCAkJAhAwgQED\/Cn57x5b8YpPCJQQqNEpgqhG4Cm2LoF4dhmtQ3W5cAWBLBEYNUp68UWpUydpjz2kPfbIUnTEknYCCKK012AG\/H\/vvffk7Tg8mPqggw7KQESEAAEINERg+PArtckm9+jww6erTRsFa+g50iBQCwIIolpQp8w6BAZEbegeTL3PPvuoY8eOde5xAQEIZIPA1KlTdeWVp2nUqN3Uu\/eb2QiKKDJFAEGUqeokGAgkgAAuQAACEEghAQRRCistKy7\/+NOPsr20xEtqs0gbMX4oKzVLHBCYncBNN92kKVOmaOutt9aaa645+wOkQKDGBBBENa6AFBZfNpfvmXyPbPdteZ82GLmBunfvXra8yQgCEEgWASZOJKs+8GZ2Agii2ZmQUiUC1024TjYX12uJXj5gEIBABgm8\/PLLeuGFF7T44otrr732ymCEhJQFArMLoixERQyJJ\/DhDx\/qwSkPBmtTaKODFmN2WeIrDQch0EICV199dXjz0EMPVdu2bcM5HxBIGgEEUdJqJCf+XPfFdZr+0\/Rge3fcW53m75STyAkTAvki4NllQ4YMCUEfkbB9OoJTfEDgvwQQRP8FwaF6BDyQ+oYJN8ws8MhOR8485wQCEMgWAYuhr776Sj169NBaa62VreCIJlMEEESZqs50BHPvV\/fq42kfa\/W2qwfbst2W6XAcL1NGAHeTQIDB1EmoBXxoCgEEUVMo8QwEIAABCEAAApkmgCDKdPUmM7h4ZtmRix8pW0GFFjnKSxCAQHIJjB49WrZnn31WHTp0UM+ePZPrLJ5BICKAIIog8P\/qEfho2ke6\/6v71brQWocsfkiw6pVOSRCAQLUI9O\/fXzaX59llCy20kE8xCCSWQIIFUWKZ4dg8EBgwYUCYWdazQ08tMf8SweYhO16FAAQSSsD7EsbWp0+fhHqJWxCYRQBBNIsFZxUmMEMzNPCLgaEUZpYFDHxAILMEzjnnHNnGjRuntddeO7NxliUwMkkEAQRRIqoh+05M+2ma7p18r8b+MFZd2nTR1otsnf2giRACEFCbNm2gAIFUEEAQpaKa0uHk9z99r6ETh+rMcWfq0s8u1fs\/vB\/M3u\/yzi564ZsXtGv7XXVsp2NViP7ndAwCOSBAiBCAQAoIIIhSUElpcPHzHz\/Xhq9tqIs+vUg\/Rf9747s3tMFrGwQb892YEIJbhu7ucrdO7HxiuOYDAhCAAAQgkBQCCKKk1AR+pJcAnkMAAhCAQOoJIIhSX4XJCOD0T05Xx\/k7auTqI3XW0mfp6hWu1otrvhisa9uuyXASLyAAAQhAAAKNEEAQNQKmJJnTJhB4bOpjOqbTMVqgsMDMp1dqvZJsMxM4gQAEIAABCCSUAIIooRWTNrc8ewzxk7Zaw18IQAACpQTyfY4gynf9ly369vO111fTvypbfmQEAQhAAAIQqCYBBFE1aWe4rDXbrqnHpz6e4QgJDQLpJ0AEEIBA4wQQRI2z4U4zCPRdsq+u+PwK3TrxVv3w0w\/ymkR3T75btuk\/TW9GTjwKAQhAAAIQqD4BBFH1mWeyRC+4OGDFATpn\/Dlq\/3J7rfjKirpuwnXBJk6fqMXmW0wLtlpQ\/KskAfKGAAQgAIGWEkAQtZQc70EAAhCAAAQgkBkCCKIUVWXSXd2v4376z5r\/0bfrf6vx64zXPV3uCdZp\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\/wMAAP\/\/bZTBUAAAAAZJREFUAwBGMss3v0H2+wAAAABJRU5ErkJggg==","height":420,"width":580}}
%---
%[output:14b5e090]
%   data: {"dataType":"text","outputData":{"text":"[07:28:55][INFO]  --- S07 | セクション 8: まとめと重要ポイント  [Stories L2] ---\n","truncated":false}}
%---
%[output:15774417]
%   data: {"dataType":"text","outputData":{"text":"[07:28:55][INFO]  S07 完了 -- EGFR バイオアクティビティ解析終了。\n","truncated":false}}
%---
%[output:2e3c57af]
%   data: {"dataType":"text","outputData":{"text":"[07:28:55][INFO]  ファイル保存先: result\\runs\\20261223_072853_s07_egfr\n","truncated":false}}
%---
