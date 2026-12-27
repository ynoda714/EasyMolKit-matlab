%[text] # F05: 部分構造を探す -- SMARTS と PAINS
%[text] **化学での問い:** 「カルボン酸をもつ薬をすべて取り出したい」「アッセイを邪魔する構造を含む化合物を除きたい」。官能基の有無は、化学者が構造を見て判断することである。これを何千件にも自動で行うには、どうすればよいか。
%[text] **計算機での表現:** SMARTS: 分子の「クラス」を書くパターン言語。SMILES が 1 つの分子を書くのに対し、SMARTS は「酸素に水素が 1 つ付いたもの」のような条件を書く。パターンを分子のグラフの一部と照合する。
%[text] **検算の考え方:** パターンは「当たったか」を見るだけで、意図した官能基かは保証しない。短い SMARTS は、似た別の基にも当たる。そこで、(1) 化学者が手で書いた答えの表と全件照合する。(2) 別の定義（RDKit の Fragments）と突き合わせる。(3) 既知の PAINS 構造が検出されるかを確かめる。
%[text] **前提:** F01 完了。追加ツールボックス不要（MATLAB 単独で実行できる）
%[text] **使う素の RDKit 呼び出し:** `py.rdkit.Chem.Fragments.fr_`\*（RDKit が定義した官能基の個数。検算用）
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
logSection("F05", "セクション 0: セットアップ", "Foundation L1"); %[output:5864ec5b]
emk.setup.initPython(); %[output:3048db90]
logInfo("F05: セットアップ完了"); %[output:107bf8f1]
%%
%[text] ## セクション 1: SMARTS で官能基を探し、手で書いた答えと照合する
logSection("F05", "セクション 1: SMARTS と手書きの答え", "Foundation L1"); %[output:3f7d930d]
%[text] **化学での意味:** アルコール、フェノール、カルボン酸、アミド、アミン。構造を見れば人は区別できる。
%[text] **計算機での表現:** SMARTS。\[CX4\] は「結合が 4 本の炭素」、\[OX2H\] は「結合が 2 本で水素が 1 つの酸素」、\[NX3;H2,H1;!\\$(NC=O)\] は「結合が 3 本、水素が 1 つまたは 2 つ、カルボニルに付かない窒素」を表す。`emk.mol.hasSubstruct`(分子, パターン) は、含むなら true を返す。分子のセル配列を渡すと、まとめて判定する。
%[text] **検算:** 5 分子 x 6 パターンの表を、構造を見て手で書いた答えと、全件照合する。
names = ["ethanol", "benzene", "aspirin", "caffeine", "acetaminophen"];
smiles = ["CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "CC(=O)Nc1ccc(O)cc1"];
nMol = numel(names);
mols = cell(1, nMol);
for i = 1:nMol
    mols{i} = emk.mol.fromSmiles(smiles(i));
end
patNames = ["ring", "alcohol", "phenol", "acid", "amide", "amine"];
patSmarts = ["c1ccccc1", "[CX4][OX2H]", "c[OX2H]", "[CX3](=O)[OX2H]", "[CX3](=O)[NX3]", "[NX3;H2,H1;!$(NC=O)]"];
%[text] **手で書いた答え（行:** パターン、列: エタノール・ベンゼン・アスピリン・カフェイン・アセトアミノフェン）
expected = logical([ ...
    0 1 1 0 1; ...   % ベンゼン環
    1 0 0 0 0; ...   % アルコール性 OH（エタノール）
    0 0 0 0 1; ...   % フェノール性 OH（アセトアミノフェン）
    0 0 1 0 0; ...   % カルボン酸（アスピリン）
    0 0 0 0 1; ...   % アミド（アセトアミノフェン。カフェインの環のカルボニルは芳香族なので、大文字 C には当たらない）
    0 0 0 0 0]);     % 第一級・第二級アミン（どれも無い）
hit = false(numel(patSmarts), nMol);
for p = 1:numel(patSmarts)
    hit(p, :) = emk.mol.hasSubstruct(mols, patSmarts(p));
end
disp(array2table(hit, VariableNames=names, RowNames=patNames)); %[output:9852546e]
if ~isequal(hit, expected)
    error("f05:handTable", "SMARTS の結果が手で書いた答えと違う");
end
logInfo("検算 1: 6 パターン x %d 分子の結果が、手で書いた答えと全件一致", nMol); %[output:969ba38c]
%%
%[text] ## セクション 2: 短い SMARTS の落とし穴
logSection("F05", "セクション 2: 短い SMARTS の落とし穴", "Foundation L1"); %[output:0be9b885]
%[text] 教科書によく載る短いパターンは、意図しない基にも当たる。"\[OH\]"       : 水酸基を探すつもりが、カルボン酸の OH にも当たる。"\[NH,NH2\]"   : アミンを探すつもりが、アミドの N-H にも当たる。
%[text] 上の精密なパターンは、「炭素の種類」「カルボニルに付かない」と条件を足して、これを避けている。
naiveSmarts = ["[OH]", "[NH,NH2]"];
naiveHit = false(numel(naiveSmarts), nMol);
for p = 1:numel(naiveSmarts)
    naiveHit(p, :) = emk.mol.hasSubstruct(mols, naiveSmarts(p));
end
disp(array2table(naiveHit, VariableNames=names, RowNames=naiveSmarts)); %[output:503ec96c]
aspirinIdx = find(names == "aspirin");
acetIdx = find(names == "acetaminophen");
if ~(naiveHit(1, aspirinIdx) && naiveHit(2, acetIdx))
    error("f05:pitfall", "想定した落とし穴が再現しなかった");
end
logInfo("検算 2: [OH] はアスピリン（酸）に、[NH,NH2] はアセトアミノフェン（アミド）に当たる。精密なパターンは当たらない"); %[output:6e2d4b26]
%%
%[text] ## セクション 3: 別の定義との突き合わせ
logSection("F05", "セクション 3: RDKit の Fragments との突き合わせ", "Foundation L1"); %[output:125404d7]
%[text] 手書きの答えは 5 分子だけである。もっと多い分子で確かめるには、別の定義と比べる。
%[text] RDKit の Fragments.fr\_\* は、RDKit が自分で定義した官能基の個数を返す（cookbook §9）。
%[text] 日用化学品 30 種と FDA 承認薬 200 種で、パターンの当たりと fr\_\* の「1 個以上」が一致するかを数える。
%[text] 一致しない行は、定義の違いである。名前を見て、どちらが意図に近いかを自分で判断する。
ev = readtable("data/list/everyday_chemicals.csv", TextType="string");
fda = readtable("data/list/fda_drugs.csv", TextType="string");
allNames = [ev.CommonName; fda.Name]';
allSmiles = [ev.SMILES; fda.SMILES]';
nAll = numel(allSmiles);
allMols = cell(1, nAll);
for i = 1:nAll
    allMols{i} = emk.mol.fromSmiles(allSmiles(i));
end
logInfo("日用化学品 %d 種と FDA 承認薬 %d 種、計 %d 分子を読み込んだ", height(ev), height(fda), nAll); %[output:7298cdab]
frCount = { ...
    @(m) double(py.rdkit.Chem.Fragments.fr_Al_OH(m)), ...
    @(m) double(py.rdkit.Chem.Fragments.fr_Ar_OH(m)), ...
    @(m) double(py.rdkit.Chem.Fragments.fr_COO(m)), ...
    @(m) double(py.rdkit.Chem.Fragments.fr_amide(m))};
cmpIdx = [2 3 4 5];   % アルコール、フェノール、カルボン酸、アミド
cmpNames = ["alcohol", "phenol", "acid", "amide"];
nDisagree = zeros(1, numel(cmpIdx));
for k = 1:numel(cmpIdx) %[output:group:9c569d90]
    mine = emk.mol.hasSubstruct(allMols, patSmarts(cmpIdx(k)));
    ref = cellfun(frCount{k}, allMols) > 0;
    nDisagree(k) = sum(mine ~= ref);
    logInfo("  %-8s  一致 %d / %d、食い違い %d: %s", cmpNames(k), sum(mine == ref), nAll, nDisagree(k), ... %[output:4ac0be9f]
        strjoin(allNames(mine ~= ref), ", ")); %[output:4ac0be9f]
end %[output:group:9c569d90]
if any(nDisagree > 0.02 * nAll)
    error("f05:fragmentsMatch", "RDKit の定義との食い違いが多すぎる");
end
logInfo("検算 3: 4 つの官能基で、RDKit の Fragments と 98%% 以上一致"); %[output:6947496e]
naiveOh = emk.mol.hasSubstruct(allMols, "[OH]");
refinedOh = emk.mol.hasSubstruct(allMols, patSmarts(2)) | emk.mol.hasSubstruct(allMols, patSmarts(3));
logInfo("水酸基を含む分子: [OH] だと %d、アルコール・フェノールに限ると %d（差はカルボン酸などの OH）", ... %[output:group:242049eb] %[output:8e323404]
    sum(naiveOh), sum(refinedOh)); %[output:group:242049eb] %[output:8e323404]
if sum(refinedOh) > sum(naiveOh)
    error("f05:refinedBound", "精密なパターンのほうが多く当たった");
end
%[text] **食い違いの例:** カルボン酸のパターンは、塩（カルボキシラート）には当たらない。fr\_COO は塩にも当たる。
%%
%[text] ## セクション 4: 大量の分子に当てる
logSection("F05", "セクション 4: 大量の分子", "Foundation L1"); %[output:4f9350bd]
%[text] 分子のセル配列を渡すと、SMARTS の解析（MolFromSmarts）が 1 回で済む。
%[text] 一致判定そのものは分子ごとに Python を 1 回呼ぶので、往復の回数は分子数と同じである
%[text] （S03 セクション 5 を参照）。SMARTS をループの中で毎回渡すより無駄がない。
%[text] **例:** FDA 承認薬 200 種の中で、カルボン酸をもつ薬の割合。
fdaMols = allMols(height(ev) + 1:end);
isAcid = emk.mol.hasSubstruct(fdaMols, patSmarts(4));
nAcid = sum(isAcid);
if numel(isAcid) ~= height(fda)
    error("f05:batchShape", "バッチ検索の結果の長さが分子数と違う");
end
logInfo("FDA 承認薬のうちカルボン酸をもつ薬: %d / %d（%.0f%%）", nAcid, height(fda), 100 * nAcid / height(fda)); %[output:15afd793]
logInfo("  例: %s", strjoin(fda.Name(find(isAcid, 5)), ", ")); %[output:8a9d0a11]
%%
%[text] ## セクション 5: PAINS -- アッセイを邪魔する構造
logSection("F05", "セクション 5: PAINS", "Foundation L1"); %[output:4a5662a6]
%[text] **化学での意味:** PAINS（Pan-Assay Interference Compounds）は、酸化還元や凝集などで、生化学アッセイに偽の陽性を出す構造の一群（Baell & Holloway 2010）。ヒットの候補から除くか、慎重に扱う。
%[text] **計算機での表現:** 数百の SMARTS の集まり（RDKit の FilterCatalog）。`emk.filter.pains` が、分子の表にHasPains・NumPainsAlerts・PainsAlerts の列を足す。パターンを自分で 1 つずつ回さなくてよい。
%[text] **検算:** 既知の PAINS 構造（キノン、アゾ）は検出され、エタノールとアスピリンは検出されない。
testSmiles = ["CCO", "O=C1C=C(O)C(=CC1=O)c1ccccc1", "c1ccc(cc1)N=Nc2ccccc2", "CC(=O)Oc1ccccc1C(=O)O"];
testNames = ["ethanol", "quinone", "azo", "aspirin"];
painsExpected = [false true true false];
testMols = cell(1, numel(testSmiles));
for i = 1:numel(testSmiles)
    testMols{i} = emk.mol.fromSmiles(testSmiles(i));
end
painsTbl = emk.filter.pains(emk.mol.toTable(testMols)); %[output:681b46f5]
disp(table(testNames', painsTbl.HasPains, painsTbl.PainsAlerts, VariableNames=["Name", "HasPains", "Alerts"])); %[output:98b20828]
if ~isequal(painsTbl.HasPains', painsExpected)
    error("f05:painsKnown", "既知の PAINS 構造の検出結果が想定と違う");
end
logInfo("検算 4: キノンとアゾは検出され、エタノールとアスピリンは検出されない"); %[output:96e50107]
fdaPains = emk.filter.pains(emk.mol.toTable(fdaMols)); %[output:7d12d588]
if ~isequal(fdaPains.HasPains, fdaPains.NumPainsAlerts > 0)
    error("f05:painsConsistent", "HasPains と NumPainsAlerts が食い違う");
end
nPains = sum(fdaPains.HasPains);
logInfo("FDA 承認薬 %d 種のうち PAINS の警告が出た薬: %d（%.0f%%）", height(fda), nPains, 100 * nPains / height(fda)); %[output:8c32f80a]
%[text] **読み方:** 警告が出ても、承認薬になった例がある。PAINS は「慎重に扱え」の目印であり、即除外の命令ではない。
%%
%[text] ## セクション 6: まとめ
logSection("F05", "セクション 6: まとめ", "Foundation L1"); %[output:830d4031]
logInfo("1. SMARTS は分子のクラスを書くパターン。短いパターンは別の基にも当たるので、条件を足して精密にする。"); %[output:30cd6295]
logInfo("2. 結果は、手で書いた答えの表と、別の定義（Fragments）で二重に検算する。食い違いは定義の違いとして読む。"); %[output:05fd13a9]
logInfo("3. 分子のセル配列を渡すとまとめて判定できる。大量の分子では、ループより速い。"); %[output:3e493fdf]
logInfo("4. PAINS は emk.filter.pains で表に足せる。警告は「慎重に扱え」の目印である。"); %[output:2e2e41bb]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:5864ec5b]
%   data: {"dataType":"text","outputData":{"text":"[07:25:06][INFO]  --- F05 | セクション 0: セットアップ  [Foundation L1] ---\n","truncated":false}}
%---
%[output:3048db90]
%   data: {"dataType":"text","outputData":{"text":"[07:25:06][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:107bf8f1]
%   data: {"dataType":"text","outputData":{"text":"[07:25:06][INFO]  F05: セットアップ完了\n","truncated":false}}
%---
%[output:3f7d930d]
%   data: {"dataType":"text","outputData":{"text":"[07:25:06][INFO]  --- F05 | セクション 1: SMARTS と手書きの答え  [Foundation L1] ---\n","truncated":false}}
%---
%[output:9852546e]
%   data: {"dataType":"text","outputData":{"text":"               ethanol    benzene    aspirin    caffeine    acetaminophen\n               _______    _______    _______    ________    _____________\n\n    ring        false      true       true       false          true     \n    alcohol     true       false      false      false          false    \n    phenol      false      false      false      false          true     \n    acid        false      false      true       false          false    \n    amide       false      false      false      false          true     \n    amine       false      false      false      false          false    \n\n","truncated":false}}
%---
%[output:969ba38c]
%   data: {"dataType":"text","outputData":{"text":"[07:25:06][INFO]  検算 1: 6 パターン x 5 分子の結果が、手で書いた答えと全件一致\n","truncated":false}}
%---
%[output:0be9b885]
%   data: {"dataType":"text","outputData":{"text":"[07:25:07][INFO]  --- F05 | セクション 2: 短い SMARTS の落とし穴  [Foundation L1] ---\n","truncated":false}}
%---
%[output:503ec96c]
%   data: {"dataType":"text","outputData":{"text":"                ethanol    benzene    aspirin    caffeine    acetaminophen\n                _______    _______    _______    ________    _____________\n\n    [OH]         true       false      true       false          true     \n    [NH,NH2]     false      false      false      false          true     \n\n","truncated":false}}
%---
%[output:6e2d4b26]
%   data: {"dataType":"text","outputData":{"text":"[07:25:07][INFO]  検算 2: [OH] はアスピリン（酸）に、[NH,NH2] はアセトアミノフェン（アミド）に当たる。精密なパターンは当たらない\n","truncated":false}}
%---
%[output:125404d7]
%   data: {"dataType":"text","outputData":{"text":"[07:25:07][INFO]  --- F05 | セクション 3: RDKit の Fragments との突き合わせ  [Foundation L1] ---\n","truncated":false}}
%---
%[output:7298cdab]
%   data: {"dataType":"text","outputData":{"text":"[07:25:17][INFO]  日用化学品 30 種と FDA 承認薬 200 種、計 230 分子を読み込んだ\n","truncated":false}}
%---
%[output:4ac0be9f]
%   data: {"dataType":"text","outputData":{"text":"[07:25:24][INFO]    alcohol   一致 229 \/ 230、食い違い 1: PIROXICAM\n[07:25:32][INFO]    phenol    一致 230 \/ 230、食い違い 0: \n[07:25:40][INFO]    acid      一致 227 \/ 230、食い違い 3: formic acid, VALPROATE SODIUM, CROMOLYN SODIUM\n[07:25:48][INFO]    amide     一致 229 \/ 230、食い違い 1: METHAZOLAMIDE\n","truncated":false}}
%---
%[output:6947496e]
%   data: {"dataType":"text","outputData":{"text":"[07:25:48][INFO]  検算 3: 4 つの官能基で、RDKit の Fragments と 98% 以上一致\n","truncated":false}}
%---
%[output:8e323404]
%   data: {"dataType":"text","outputData":{"text":"[07:25:54][INFO]  水酸基を含む分子: [OH] だと 116、アルコール・フェノールに限ると 70（差はカルボン酸などの OH）\n","truncated":false}}
%---
%[output:4f9350bd]
%   data: {"dataType":"text","outputData":{"text":"[07:25:54][INFO]  --- F05 | セクション 4: 大量の分子  [Foundation L1] ---\n","truncated":false}}
%---
%[output:15afd793]
%   data: {"dataType":"text","outputData":{"text":"[07:25:55][INFO]  FDA 承認薬のうちカルボン酸をもつ薬: 44 \/ 200（22%）\n","truncated":false}}
%---
%[output:8a9d0a11]
%   data: {"dataType":"text","outputData":{"text":"[07:25:55][INFO]    例: OFLOXACIN, NALIDIXIC ACID, INDOMETHACIN, SULBACTAM, TAZOBACTAM\n","truncated":false}}
%---
%[output:4a5662a6]
%   data: {"dataType":"text","outputData":{"text":"[07:25:55][INFO]  --- F05 | セクション 5: PAINS  [Foundation L1] ---\n","truncated":false}}
%---
%[output:681b46f5]
%   data: {"dataType":"text","outputData":{"text":"[07:25:57][INFO]  pains: 2 \/ 4 row(s) have PAINS alerts\n","truncated":false}}
%---
%[output:98b20828]
%   data: {"dataType":"text","outputData":{"text":"      Name       HasPains                 Alerts             \n    _________    ________    ________________________________\n\n    \"ethanol\"     false      \"\"                              \n    \"quinone\"     true       \"quinone_D(2), imine_one_A(321)\"\n    \"azo\"         true       \"azo_A(324)\"                    \n    \"aspirin\"     false      \"\"                              \n\n","truncated":false}}
%---
%[output:96e50107]
%   data: {"dataType":"text","outputData":{"text":"[07:25:57][INFO]  検算 4: キノンとアゾは検出され、エタノールとアスピリンは検出されない\n","truncated":false}}
%---
%[output:7d12d588]
%   data: {"dataType":"text","outputData":{"text":"[07:27:09][INFO]  pains: 16 \/ 200 row(s) have PAINS alerts\n","truncated":false}}
%---
%[output:8c32f80a]
%   data: {"dataType":"text","outputData":{"text":"[07:27:09][INFO]  FDA 承認薬 200 種のうち PAINS の警告が出た薬: 16（8%）\n","truncated":false}}
%---
%[output:830d4031]
%   data: {"dataType":"text","outputData":{"text":"[07:27:09][INFO]  --- F05 | セクション 6: まとめ  [Foundation L1] ---\n","truncated":false}}
%---
%[output:30cd6295]
%   data: {"dataType":"text","outputData":{"text":"[07:27:09][INFO]  1. SMARTS は分子のクラスを書くパターン。短いパターンは別の基にも当たるので、条件を足して精密にする。\n","truncated":false}}
%---
%[output:05fd13a9]
%   data: {"dataType":"text","outputData":{"text":"[07:27:09][INFO]  2. 結果は、手で書いた答えの表と、別の定義（Fragments）で二重に検算する。食い違いは定義の違いとして読む。\n","truncated":false}}
%---
%[output:3e493fdf]
%   data: {"dataType":"text","outputData":{"text":"[07:27:09][INFO]  3. 分子のセル配列を渡すとまとめて判定できる。大量の分子では、ループより速い。\n","truncated":false}}
%---
%[output:2e2e41bb]
%   data: {"dataType":"text","outputData":{"text":"[07:27:09][INFO]  4. PAINS は emk.filter.pains で表に足せる。警告は「慎重に扱え」の目印である。\n","truncated":false}}
%---
