# 再現可能研究：RP00–RP11

> 公開論文の MATLAB 再現実験の全一覧です。
> 各再現は、使ったソフトの版を記録し、それぞれの成功基準を持ちます。表には RP12 もありますが、コードは公開していません。「試しやすさ」と「論文との比較」の符号は、[格付けの読み方](#格付けの読み方)で説明しています。
> 手法・考察・再現手順の詳細は各 `repro/<id>/README.md` を参照してください。

## 再現実験一覧

以下の数値はすべて、MATLAB R2026b・Python 3.14・RDKit 2026.09.3 で取得しました。Windows Desktop は 2026-12-25（GPU は RTX 3060。使ったのは注記のある所だけ）、MATLAB Online（Linux、CPU のみ）は 2026-12-26 です。Online の列には所要時間も書きます。

| ID | 論文（年） | タスク | 手法 | データセット | 結果: Desktop | 結果: MATLAB Online | 試しやすさ | 論文との比較 |
|---|---|---|---|---|---|---|---|---|
| [RP00](../../repro/rp00_esol/) | Delaney (2004) | 回帰（水溶性） | 線形回帰（物理化学記述子） | ESOL 1,128 件 | CV RMSE=1.017, R²=0.765 | 同じ（23 秒） | E1 手軽 | C2 ベースライン |
| [RP01](../../repro/rp01_esol/) | Delaney (2004) 拡張 | 回帰（水溶性） | 線形回帰 + TPSA/QED/SA Score | ESOL 1,128 件 | CV RMSE=0.978, R²=0.781 | 同じ（18 秒） | E1 手軽 | C2 ベースライン |
| [RP02](../../repro/rp02_bbbp/) | Wu et al. (2018) MoleculeNet | 分類（BBBP） | ECFP4 (2048-bit) + Logistic Regression（nested CV、scaffold は診断） | BBBP 2,039 件 | ROC-AUC CV=0.914 | 同じ（145 秒） | E2 準備が必要 | C1 同じ分割 |
| [RP03](../../repro/rp03_gnn/)（Python） | Yang et al. (2019) | 分類（BBBP） | Graph Convolutional Network（3 層）、PyTorch Geometric | BBBP 2,039 件 | ROC-AUC CV=0.899 | 0.899（98 秒） | E3 重い | C2 ベースライン |
| [RP03](../../repro/rp03_gnn/)（MATLAB） | Yang et al. (2019) | 分類（BBBP） | MATLAB Deep Learning Toolbox の 3 層 GCN（batch normalization なし） | BBBP 2,039 件 | ROC-AUC CV=0.887（GPU、432 秒） | 0.887（CPU、653 秒） | E3 重い | C2 ベースライン |
| [RP04](../../repro/rp04_chemberta/)（主経路） | Chithrananda et al. (2020) | 分類（BBBP） | ChemBERTa CLS 埋め込み + ロジスティック回帰（Python） | BBBP 2,039 件 | ROC-AUC CV=0.927 | 同じ（44 秒） | E3 重い | C2 ベースライン |
| [RP04](../../repro/rp04_chemberta/)（MATLAB 分類器） | Chithrananda et al. (2020) | 分類（BBBP） | 同じ埋め込み。MATLAB `fitclinear`、または MATLAB での ONNX 推論（f1a） | BBBP 2,039 件 | ROC-AUC CV=0.914 | 同じ（30 秒。f1a は 377 秒） | E3 重い | C2 ベースライン |
| [RP05](../../repro/rp05_shap/) | Rodriguez-Perez & Bajorath (2020) | 説明可能 AI | shap.LinearExplainer + LR | BBBP 2,039 件 | ROC-AUC CV=0.910, Spearman ρ=0.927 | 同じ（514 秒） | E2 準備が必要 | C3 論文に数値なし |
| [RP06](../../repro/rp06_freesolv/) | Mobley & Guthrie (2014) | 回帰（水和自由エネルギー） | Morgan ECFP4 + 明示的最小二乗 Ridge | FreeSolv 642 件 | RMSE CV=2.102, R² CV=0.699 | 同じ（9 秒） | E1 手軽 | C2 ベースライン |
| [RP07](../../repro/rp07_lipophilicity/) | Wu et al. (2018) MoleculeNet | 回帰（LogD） | Morgan ECFP4 + MATLAB Random Forest（`TreeBagger`） | Lipophilicity 4,200 件 | pooled OOF RMSE CV=0.846 | 同じ（229 秒） | E2 準備が必要 | C2 ベースライン |
| [RP08](../../repro/rp08_bace/) | Wu et al. (2018) MoleculeNet | 分類（BACE） | Morgan ECFP4 (2048-bit) + Random Forest（nested scaffold CV） | BACE 1,513 件 | ROC-AUC CV=0.8755 | 同じ（737 秒） | E3 重い | C1 同じ分割 |
| [RP09](../../repro/rp09_qed/) | Bickerton et al. (2012) | 記述子検証（QED） | RDKit QED（ML 不要） | 凍結 ChEMBL 経口薬スナップショット 1,893 件 | Tier1=PASS, Tier2 mean=0.530, frac(QED>0.67)=0.332, Tier3=UNVERIFIED | 同じ（10 秒） | E1 手軽 | C3 論文に数値なし |
| [RP10](../../repro/rp10_lipinski/) | Lipinski et al. (2001) | フィルター検証（Ro5） | RDKit 記述子 + `emk.filter.lipinski()` | ChEMBL 経口薬 1,893 件 | pass_relaxed=0.919, pass_strict=0.775 | 同じ（14 秒） | E1 手軽 | C3 論文に数値なし |
| [RP11](../../repro/rp11_clintox/) | Wu et al. (2018) MoleculeNet | 分類（ClinTox 2 タスク） | Morgan ECFP4 + MATLAB ロジスティック回帰（nested stratified CV） | ClinTox 1,480 valid / 1,484 raw | CT_TOX AUC=0.807, FDA AUC=0.820 | 同じ（44 秒） | E1 手軽 | C2 ベースライン |
| RP12（コードは未公開） | Wu et al. (2018) MoleculeNet / NIH Tox21 | 多タスク分類（Tox21 12 タスク） | Morgan ECFP4 + MATLAB Random Forest（`TreeBagger`; paper-protocol + CV） | Tox21 7,831 件 | R2026b では再実行していない（以前の結果: paper-protocol mean test AUC=0.819, CV mean AUC=0.820） | 未実行 | 未評価 | 未評価 |

「同じ」は、表の桁数で Desktop の列と一致するという意味です。RP03 の Python GCN だけは小数第 4 位が異なります（Desktop 0.8985、Online 0.8990）。再実行したのは主スクリプトだけで、補助の診断スクリプト（RP02・RP06・RP07 の scikit-learn との比較など）は再実行していません。

### 以前の記録との差

4 つの値が、以前に記録した数値（MATLAB R2026a、RDKit 2024.03.6）と異なります。原因は未確認です（わかっている変更はライブラリの版だけです）。

| RP | 以前の記録 | R2026b |
|---|---|---|
| RP01 Model B | CV RMSE=0.980, R²=0.780 | CV RMSE=0.978, R²=0.781 |
| RP03 Python | ROC-AUC CV=0.904 | ROC-AUC CV=0.899（1σ 以内） |
| RP08 | ROC-AUC CV=0.8815 | ROC-AUC CV=0.8755 |
| RP10 | pass_relaxed=0.914 | pass_relaxed=0.919 |

### 論文との比較

上の「結果」の列は EasyMolKit 自身の実測です。この表は、論文が報告する数値を横に並べ、プロトコルが同じかどうかを示します。各 README の PASS は、EasyMolKit が置いた運用上の下限であり、論文のしきい値ではありません。

| RP | 論文の値（プロトコル） | EasyMolKit の値（プロトコル） | 同じプロトコルか | Python で動く部分（主経路） |
|---|---|---|---|---|
| RP00 | R² 0.72（in-sample、2,874 cpds）、R² 0.55（blind test、528 cpds） | R² 0.765（5-fold CV） | いいえ | RDKit の記述子。モデルは MATLAB |
| RP01 | R² 0.72 と 0.69（in-sample） | R² 0.781（5-fold CV） | いいえ | RDKit の記述子。モデルは MATLAB |
| RP02 | ROC-AUC 0.699（Wu et al. Table 6、Logreg、scaffold split、単一 test） | 0.683（固定 scaffold 80/10/10、test）、0.878（scaffold 5-fold CV）、0.914（random nested CV） | 0.683 のみ同じ | RDKit と scikit-learn（主モデル） |
| RP03 | 比較なし（論文のモデルは directed MPNN。この RP は GCN） | ROC-AUC 0.899（Python）、0.887（MATLAB） | いいえ | Python 版: PyTorch Geometric。MATLAB 版: RDKit のみ |
| RP04 | ROC-AUC 0.643（ChemBERTa 10M、fine-tuning、scaffold 80/10/10） | 0.927 / 0.914（凍結した埋め込み + 分類器、random CV） | いいえ | transformers（埋め込み）。分類器は Python または MATLAB |
| RP05 | なし（論文は logistic regression に SHAP を使っていない） | Spearman ρ 0.927（linear SHAP と参照の比較） | いいえ | shap と scikit-learn |
| RP06 | RMSE 1.74（MoleculeNet、XGBoost、random split） | RMSE 2.102（Ridge、5-fold CV） | いいえ（モデルが違う） | RDKit のフィンガープリント。モデルは MATLAB |
| RP07 | RMSE 0.799（MoleculeNet、XGBoost、random split） | RMSE 0.846（Random Forest、pooled OOF CV） | いいえ（モデルが違う） | RDKit のフィンガープリント。モデルは MATLAB |
| RP08 | ROC-AUC 0.867（Wu et al. Table 3、Random Forest、scaffold split、test） | 0.8697（固定 scaffold 80/10/10、test）、0.8755（nested scaffold CV） | 0.8697 は同じ | RDKit と scikit-learn（主モデル） |
| RP09 | Tier 3 は比較していない（UNVERIFIED） | Tier 1 PASS | 該当なし | RDKit（ML なし） |
| RP10 | 比較できる数値なし（ルールの定義） | pass_relaxed 0.919 | 該当なし | RDKit |
| RP11 | ROC-AUC 0.722（Wu et al. Table 6、2 タスクをまとめた 1 つの値） | 0.807 / 0.820（2 タスク、nested stratified CV） | いいえ（粒度が違う） | RDKit のフィンガープリント。モデルは MATLAB |

論文自身の split 方式で比べているのは、RP02（0.683 と 0.699）と RP08（0.8697 と 0.867）の 2 つです。どちらも「同じ split 方式での比較」で、前処理やハイパーパラメータの選び方は論文と異なる可能性があるため、完全な再現とは見なしません。それ以外の行は、同じ系統の手法を公開データで組み直したベースラインです。Python なしで再現できた行はありません。特徴量化（RDKit）はすべての RP で Python で動き、主モデルも RP02、RP03（Python 版）、RP04、RP05、RP08 では Python で動きます。

### 何がどちらで動くか（実測であり、優劣ではありません）

- **特徴量化**（SMILES からフィンガープリント・記述子・グラフへ）は、全再現で Python で動く RDKit を使います。RP00、RP01、RP06、RP07、RP11 の統計と古典的なモデルは MATLAB で動き、RP02 と RP08 の主モデルは scikit-learn で動きます。
- **GCN**（RP03）: MATLAB の Deep Learning Toolbox の 3 層 GCN が AUC = 0.887 ± 0.015 を達成（Python 0.899 ± 0.017、Δ = −0.011 < 1σ、実質的に同等）。グラフ特徴量化は Python が必要です。
- **LLM 埋め込み**（RP04）: Python でトークン化し、MATLAB が ONNX 推論とロジスティック回帰を行います。AUC = 0.914 ± 0.009（分類器を MATLAB に移した場合。Python の分類器は 0.927 ± 0.011。2 つの経路は fold と正則化も違います。RP04 を参照）。ONNX の忠実性を確認済みです（2 つの ONNX の経路は同じ AUC、0.9137）。
- **SHAP**（RP05）: MATLAB の線形 SHAP は Python と一致します（Spearman ρ は C=1.0 で 0.927、C=0.10 で 0.836）。`shap` ライブラリの `TreeExplainer` / `KernelExplainer` は MATLAB にありません。

**MATLAB で線形モデルを学習するときに効く設定（RP02、RP05）:**

1. ソルバーを `lbfgs` に明示指定する——デフォルトの SGD は高次元スパース特徴量で性能が劣化します
2. 正則化スケールを意識する——`Lambda = 1/n`（MATLAB）≡ `C ≈ n`（sklearn）。規約は逆ですが性能は同等です
3. 前処理（SMILES → フィンガープリント）は RDKit が必須で、ML の学習だけを MATLAB が担います

### 数値の集計の仕方

再現ごとの「CV」の値は、まったく同じ方法で計算されているわけではありません。2 つの再現を並べる前に、次のように読んでください。

| RP | CV の結果の平均と散らばり | 標準偏差（fold 間の散らばり） |
|---|---|---|
| RP00 | すべての out-of-fold 予測をまとめた RMSE と R²（fold 平均は参考値のみ） | 標本（ddof=1）、MATLAB |
| RP01 | fold ごとの値の平均 | 標本（ddof=1）、MATLAB |
| RP02 | outer fold の AUC の平均 | 標本（ddof=1）、Python。`metrics.json` に記録 |
| RP03 | fold ごとの AUC の平均 | Python: 母集団（ddof=0）、MATLAB: 標本（ddof=1） |
| RP04 | fold ごとの AUC の平均 | Python: 母集団（ddof=0）、MATLAB: 標本（ddof=1） |
| RP05 | fold ごとの AUC の平均 | Python: 母集団（ddof=0） |
| RP06 | fold ごとの値の平均 | 標本（ddof=1）、MATLAB |
| RP07 | すべての out-of-fold 予測をまとめた RMSE と R²（合否の確認は pooled RMSE） | 標本（ddof=1）、MATLAB |
| RP08 | fold ごとの AUC の平均 | 標本（ddof=1）、Python |
| RP11 | fold ごとの AUC の平均 | 標本（ddof=1）、MATLAB |

- 5 fold の母集団標準偏差は、標本標準偏差より 1.12 倍小さくなります。RP03 の Python の値（0.0172）は、標本標準偏差にすると約 1.12 倍大きくなります。GCN の差（Δ = −0.011）が 1σ 以内という記述は、どちらの定義でも成り立ちます。
- 同じモデルでも、まとめた値と fold 平均の値は少し違います。RP00（まとめた値）と RP01（fold 平均）は、同じ 4 記述子のモデルでも厳密には同じ条件の比較ではありません。
- RP04: Python 経路と MATLAB 経路は、fold の割り当てと正則化の強さも違います（`repro/rp04_chemberta/README.jp.md` を参照）。両者の差は分類器だけの効果ではありません。
- RP03、RP04、RP05 の `metrics.json` は、標準偏差の定義を記録していません。この表を参照してください。

### データと固定の方法

| データ | 使う再現 | 入手 | 照合 |
|---|---|---|---|
| ChEMBL の経口薬（`data/benchmark/chembl_oral_drugs.csv`） | RP09、RP10 | リポジトリに同梱 | RP09 は SHA-256 が違えば止まる。RP10 はハッシュを記録 |
| ESOL（DeepChem） | RP00、RP01 | 初回にダウンロード | ハッシュを記録するが、比較しない |
| BBBP（DeepChem） | RP02〜RP05 | 初回にダウンロード | なし |
| FreeSolv（DeepChem） | RP06 | 初回にダウンロード | なし |
| Lipophilicity（DeepChem） | RP07 | 初回にダウンロード | ハッシュを記録するが、比較しない |
| BACE（DeepChem） | RP08 | 初回にダウンロード | 固定の SHA-256 と比較し、違えば致命的な診断として記録する |
| ClinTox（DeepChem） | RP11 | 初回にダウンロード | 固定の SHA-256 と違えば止まる |
| `seyonec/ChemBERTa-zinc-base-v1`（Hugging Face） | RP04 | 初回にダウンロード | 版（revision）の指定なし |

DeepChem のファイルには版の番号がなく、ダウンロードしたファイルは `data/benchmark/` に残ります。比較をしない再現では、配布元でデータが変わってもスクリプトは気づかず、上の表と違う数値になることがあります。診断用の `rp07_primary_source_check` は、GitHub の DeepChem の `master` ブランチのファイルも読みます。

### MATLAB Online で実行するとき

- 先に `emk.setup.installExtra("repro")` で Python ライブラリを導入します（約 2 分、`~/emk_site` に約 1.9 GB）。このフォルダーはセッションが終わると消えるので、セッションごとに導入し直します。
- RP03（MATLAB）は CPU で約 11 分かかります（Desktop の GPU では約 7 分）。
- RP05: 探索用の `shapley()`（F3）は、想定時間が予算 600 秒を超えるため `n_eval` = 1 で止まります。ロジスティック回帰と線形 SHAP の結果には影響しません。
- RP04: Hugging Face に接続でき、`rp04_chemberta_f1a.m` が使うサポートパッケージ「Deep Learning Toolbox Converter for ONNX Model Format」は導入済みです。
- RP09 と RP10 は同梱の CSV を読むので、データのダウンロードは要りません。
- RP00〜RP11 の全部で、導入を除いて合計約 50 分です。

## 格付けの読み方

各再現には 2 つの格付けを付けています。読み手がすることと、何を比べたかを表すもので、MATLAB と Python のどちらが優れているかは表しません。読み手は Python を書きません。どの再現も MATLAB のスクリプトから始め、必要なところで内部から Python を呼びます（どの部分が Python で動くかは、表「論文との比較」にあります）。

**試しやすさ: 追試するのにどれだけかかるか。** 導入の重さと実行時間のうち、重い方を採ります。実行時間は主スクリプトで、Desktop と MATLAB Online の長い方です。

| 符号 | 導入 | 実行時間 | 再現 |
|---|---|---|---|
| E1 手軽 | `emk.setup.install` のみ（RDKit） | 1 分以内 | RP00、RP01、RP06、RP09、RP10、RP11 |
| E2 準備が必要 | scikit-learn や shap などの小さな追加 | 10 分以内 | RP02、RP05、RP07 |
| E3 重い | PyTorch、PyTorch Geometric、transformers の追加（`repro` グループ全体で約 1.9 GB） | 10 分超 | RP03、RP04、RP08 |

RP07 は実行時間で E2、RP08 は実行時間（MATLAB Online で 737 秒）で E3 です。パッケージ個別の容量は計測していません。

**論文との比較: 結果を論文の横に並べられるのはどこまでか。**

| 符号 | 意味 | 再現 |
|---|---|---|
| C1 同じ分割 | 論文自身の分割方式で数値を並べた | RP02、RP08 |
| C2 ベースライン | 同じ系統の手法を公開データで組み直した。論文の値は条件が違う参考値 | RP00、RP01、RP03、RP04、RP06、RP07、RP11 |
| C3 論文に数値なし | 比べられる数値がない（定義やルールの確認、または論文が使わない手法） | RP05、RP09、RP10 |

完全な再現と呼ぶものはありません。各 README の PASS は、EasyMolKit が自分に課した下限であり、論文のしきい値ではありません。
