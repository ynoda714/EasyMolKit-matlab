# チュートリアル一覧 — EasyMolKit

教材は日英各 27 本です。**この 27 本で打ち止め**で、今後は増やしません（誤りの修正と、MATLAB や API の変更への追随は行います）。
このリポジトリの中心は、公開論文の[再現集](repro.ja.md)です。
概要は [README.ja.md](README.ja.md) を参照してください。英語版: [../tutorials.md](../tutorials.md)。

始めるときは、`main_emk.m` の Section 0a と 0b を実行してから、教材のファイルを開きます。ファイル名は表の番号で始まり（例: `f01_molecules_and_files.m`）、各節の見出しの下にリンクしたフォルダーにあります。

- 対応する MATLAB は R2026b です。
- 日英とも 27 本すべてを MATLAB Online（R2026b Update 2、GPU なし）で実行できることを確認しました。
- 以前の構成の教材は、公開タグ [v1.4.4](https://github.com/ynoda714/EasyMolKit-matlab/tree/v1.4.4) にあります（保守しません）。

Toolbox を使うには、利用権限（ライセンス）が必要です。
表の「必要な Toolbox」は、ないと教材の全体または一部を実行できないものです。「あると使うもの」は、ない場合は代替の処理に切り替わるか、その節を飛ばします。
どちらも教材のコードを読んで判定したもので、Toolbox がない環境での実行は確認していません。

---

## Foundation

[examples/japanese/foundation/](../../examples/japanese/foundation/)。追加の Toolbox は不要です（MATLAB 単独で実行できます）。

| # | 題名 | 学ぶこと |
|---|---|---|
| F01 | 分子を作る・描く・読み書きする | SMILES、分子オブジェクト、SDF ファイル |
| F02 | 分子の性質を数にする | 記述子と Lipinski の Ro5 |
| F03 | 分子を 0 と 1 の列にする | フィンガープリント |
| F04 | 類似検索 | 「似ている」を数値にする |
| F05 | 部分構造を探す | SMARTS と PAINS |

---

## Stories

[examples/japanese/stories/](../../examples/japanese/stories/)。追加の Toolbox は不要です（MATLAB 単独で実行できます）。

| # | 題名 | 学ぶこと | ネットワーク |
|---|---|---|---|
| C01 | 押収品スクリーニング | 構造の類似で候補を絞り込む | 不要 |
| S03 | 構造アラート | 問題化合物の検出 | 不要 |
| S05 | 未知物質の同定 | 法科学の参照データベースとの照合 | 不要 |
| S06 | PubChem で化合物を検索する | データベース検索 | 必要 |
| S07 | ChEMBL から生物活性データを取得する | 活性データの取得と整理 | 必要 |

---

## Analytics

[examples/japanese/analytics/](../../examples/japanese/analytics/)

| # | 題名 | 学ぶこと | 必要な Toolbox | あると使うもの |
|---|---|---|---|---|
| A01 | PCA による化学空間マッピング | 次元削減と可視化 | Statistics and Machine Learning | — |
| A02 | 分子クラスタリング | 階層クラスタリングと k-means | Statistics and Machine Learning | — |
| A03 | QSAR 回帰 | 記述子から LogP を予測する | Statistics and Machine Learning | — |
| A04 | 薬物分類 | 分類モデルと ROC 曲線 | Statistics and Machine Learning | — |
| A05 | ニューラルネットワークによる分子特性予測 | 学習・検証・テストの分け方 | Deep Learning、Statistics and Machine Learning | — |
| A06 | 用量反応曲線フィッティング | Hill 式と EC50 の推定 | Curve Fitting | — |
| A07 | 骨格（スキャフォールド）を数える | Murcko 骨格と R 基 | — | — |
| A08 | 質量分析 x ケモインフォマティクス | ピーク検出と照合 | Signal Processing | — |
| A09 | PFAS と環境化学物質スクリーニング | SMARTS と優先順位付け | — | Optimization、Statistics and Machine Learning |
| A10 | リード最適化 | 多目的の物性最適化 | — | Optimization |

---

## Research

[examples/japanese/research/](../../examples/japanese/research/)

| # | 題名 | 学ぶこと | 必要な Toolbox | あると使うもの |
|---|---|---|---|---|
| R01 | GPU による大規模類似度スクリーニング | 行列演算による高速化 | — | Parallel Computing（CUDA 対応 GPU） |
| R02 | PK/PD シミュレーション | 1 コンパートメントモデル | Statistics and Machine Learning | SimBiology |
| R03 | 法科学ケモメトリクス | 多クラス分類とバッチ処理 | Statistics and Machine Learning | — |
| R04 | タンパク質-リガンド解析 | 配列解析とリガンドの比較 | — | Bioinformatics、Biopython |
| R05 | 分子言語モデル | SMILES の生成 | Deep Learning、Statistics and Machine Learning | — |
| R06 | REINFORCE | 分子特性で生成を調整する | Deep Learning、Statistics and Machine Learning | Reinforcement Learning |
| R07 | メタボロミクス | 血漿バイオマーカーの解析 | — | Statistics and Machine Learning、Bioinformatics、SimBiology、Biopython |

> Biopython は Python のライブラリです（Desktop では `emk.setup.installExtra("biopython")`）。
>
> R07 は、Biopython があると KEGG の API を呼びます。KEGG の API は[学術利用者の学術目的に限られます](https://www.kegg.jp/kegg/rest/)。

---

## 再現可能研究

論文・手法・データセット・結果の一覧は [repro.ja.md](repro.ja.md) を参照してください。
