%[text] # F02: 分子の性質を数にする -- 記述子と Lipinski の Ro5
%[text] **化学での問い:** 構造式だけから、飲み薬になりそうか（腸から吸収されそうか）を見積もるには、どうすればよいか。
%[text] **計算機での表現:** 分子の性質を数にしたもの（記述子: 分子量、LogP、TPSA、水素結合の供与体・受容体の数）。LogP は油と水への溶けやすさの比の対数、TPSA は極性表面積（極性原子の表面積の合計、単位 A^2）。どちらもセクション 3 で定義と単位を詳しく見る。Lipinski の Ro5 は、この 4 つの数に上限を決めて、違反した数を数えるだけの規則である。
%[text] **検算の考え方:** RDKit の値をうのみにしない。分子式から手計算した分子量、構造から数えた水素結合供与体の数と照合する。データベースが持つ値（ChEMBL）とも突き合わせ、一致しない行があれば理由を調べる。Ro5 の違反数は、論理式を自分で書いて、関数の結果と全行で一致するかを確かめる。
%[text] **前提:** F01 完了。追加ツールボックス不要（MATLAB 単独で実行できる）
%[text] **使う素の RDKit 呼び出し:** なし（記述子は `emk.descriptor.calculate`、Ro5 は `emk.filter.lipinski`）
%[text] **参考文献:** Lipinski CA et al. (1997) Adv Drug Deliv Rev 23:3-25. doi:10.1016/S0169-409X(96)00423-1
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
logSection("F02", "セクション 0: セットアップ", "Foundation L1"); %[output:88826142]
emk.setup.initPython(); %[output:12d31378]
logInfo("F02: セットアップ完了"); %[output:6b9cac21]
%%
%[text] ## セクション 1: 記述子を 1 分子ずつ計算し、手計算と照合する
logSection("F02", "セクション 1: 記述子と手計算の照合", "Foundation L1"); %[output:63ed3ca9]
%[text] **化学での意味:** 分子量は原子量の合計、水素結合供与体は N-H・O-H の数、といった構造から決まる量。
%[text] **計算機での表現:** `emk.descriptor.calculate` が、分子オブジェクトから記述子を struct で返す。
%[text] **検算:** 分子式（人が書いた値）から分子量を手計算し、RDKit の分子量と比べる。水素結合供与体（HBD）は、構造式の -OH・-NH を数えた値と比べる。
names = ["ethanol", "aspirin", "ibuprofen", "caffeine", "paracetamol"];
smiles = ["CCO", "CC(=O)Oc1ccccc1C(=O)O", "CC(C)Cc1ccc(cc1)C(C)C(=O)O", ...
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "CC(=O)Nc1ccc(O)cc1"];
formulaHand = ["C2H6O", "C9H8O4", "C13H18O2", "C8H10N4O2", "C8H9NO2"];   % 人が書いた分子式
hbdHand = [1 1 1 0 2];   % 構造式の -OH、-COOH、-NH を数えた値
atomW = struct("C", 12.011, "H", 1.008, "N", 14.007, "O", 15.999);   % 原子量
nMol = numel(names);
massHand = zeros(1, nMol);
for i = 1:nMol
    tok = regexp(formulaHand(i), "([A-Z][a-z]?)(\d*)", "tokens");
    for t = 1:numel(tok)
        cnt = str2double(tok{t}{2});
        if isnan(cnt)
            cnt = 1;   % 添字が無い元素は 1 個
        end
        massHand(i) = massHand(i) + atomW.(tok{t}{1}) * cnt;
    end
end
props = ["MolWt", "LogP", "TPSA", "NumHDonors", "NumHAcceptors", "MolFormula"];
mols = cell(1, nMol);
massRdkit = zeros(1, nMol);
hbdRdkit = zeros(1, nMol);
formulaRdkit = strings(1, nMol);
logpRdkit = zeros(1, nMol);
tpsaRdkit = zeros(1, nMol);
hbaRdkit = zeros(1, nMol);
for i = 1:nMol
    mols{i} = emk.mol.fromSmiles(smiles(i));
    d = emk.descriptor.calculate(mols{i}, props);
    massRdkit(i) = d.MolWt;
    logpRdkit(i) = d.LogP;
    tpsaRdkit(i) = d.TPSA;
    hbdRdkit(i) = d.NumHDonors;
    hbaRdkit(i) = d.NumHAcceptors;
    formulaRdkit(i) = string(d.MolFormula);
end
tbl1 = table(names', massHand', massRdkit', hbdHand', hbdRdkit', logpRdkit', tpsaRdkit', hbaRdkit', ...
    VariableNames=["Name", "MassHand", "MassRdkit", "HbdHand", "HbdRdkit", "LogP", "TPSA", "HBA"]);
disp(tbl1); %[output:5e86ec9c]
if ~isequal(formulaRdkit, formulaHand)
    error("f02:formulaCheck", "RDKit の分子式が、人が書いた分子式と違う");
end
if max(abs(massRdkit - massHand)) > 0.01
    error("f02:massCheck", "分子量が手計算と 0.01 以上ずれている");
end
if ~isequal(hbdRdkit, hbdHand)
    error("f02:hbdCheck", "水素結合供与体の数が、構造から数えた値と違う");
end
logInfo("検算 1: 分子式、分子量（差 %.4f 以下）、水素結合供与体が手計算と一致", max(abs(massRdkit - massHand))); %[output:4cdf0166]
%[text] **読み方:** HBA（受容体）は手で数えにくい。定義が複数あり、ツールごとに数が違う（セクション 5 で確かめる）。イブプロフェンの HBA は RDKit では 1（カルボン酸の 1 か所）である。
%%
%[text] ## セクション 2: まとめて計算する -- 1 分子ずつの結果と一致するか
logSection("F02", "セクション 2: まとめて計算する", "Foundation L1"); %[output:136bce97]
%[text] **計算機での表現:** 分子のセル配列を batchCalculate に渡すと、1 行 = 1 分子の table が返る。Python との往復が 1 回で済むので、数千分子では速い。
%[text] **検算:** 型（table、double）、形（行数 = 分子数）、値（1 分子ずつ計算した結果と同じ）。
batchTbl = emk.descriptor.batchCalculate(mols, ["MolWt", "LogP", "TPSA"]);
if ~istable(batchTbl) || height(batchTbl) ~= nMol
    error("f02:batchShape", "batchCalculate の戻り値の型または行数が違う");
end
if max(abs(batchTbl.MolWt' - massRdkit)) > 1e-9 || max(abs(batchTbl.LogP' - logpRdkit)) > 1e-9 ...
        || max(abs(batchTbl.TPSA' - tpsaRdkit)) > 1e-9
    error("f02:batchValue", "まとめて計算した値が、1 分子ずつの値と違う");
end
logInfo("検算 2: batchCalculate は %d 分子で 1 分子ずつの結果と一致", nMol); %[output:2d7ce039]
%%
%[text] ## セクション 3: 記述子の意味
logSection("F02", "セクション 3: 記述子の意味", "Foundation L1"); %[output:811a532b]
%[text] MolWt  分子量 \[g/mol\]。大きいほど膜を通りにくい。
%[text] LogP   オクタノール-水の分配係数の対数（脂溶性）。正で油になじみ、負で水になじむ。ここの LogP は、原子の種類から足し上げる推定値（Wildman-Crippen 法）で、実測値ではない。
%[text] TPSA   極性表面積 \[A^2\]。極性の高い原子（N、O と、それに付く H）の表面積の合計。目安: 経口吸収には 140 未満、脳へ届く薬には 90 未満。
%[text] HBD・HBA  水素結合の供与体・受容体の数。多いほど水になじみ、膜を通りにくい。
%[text] 目安はあくまで経験則である。生物製剤、プロドラッグ、能動輸送で吸収される薬には当てはまらない。
%%
%[text] ## セクション 4: Ro5 -- 4 つの上限と違反数
logSection("F02", "セクション 4: Ro5", "Foundation L1"); %[output:03b70f02]
%[text] **化学での意味:** Lipinski は経口薬の統計から、吸収が悪くなる条件を 4 つ見つけた。分子量 \> 500、LogP \> 5、HBD \> 5、HBA \> 10（どれも 5 の倍数なので Rule of Five）。
%[text] **計算機での表現:** 4 つの比較の結果を足した「違反数」。MaxViolations 以下なら通過。
%[text] **検算:** 自分で書いた論理式の違反数と、`emk.filter.lipinski` の結果が全行で一致するか。
smallTbl = table(names', massRdkit', logpRdkit', hbdRdkit', hbaRdkit', ...
    VariableNames=["Name", "MolWt", "LogP", "NumHDonors", "NumHAcceptors"]);
ro5Small = emk.filter.lipinski(smallTbl); %[output:94535b71]
violHand = (smallTbl.MolWt > 500) + (smallTbl.LogP > 5) + (smallTbl.NumHDonors > 5) ...
    + (smallTbl.NumHAcceptors > 10);
if ~isequal(ro5Small.Violations_Ro5, violHand)
    error("f02:ro5Small", "違反数が手書きの論理式と違う");
end
disp(ro5Small); %[output:435c624b]
logInfo("検算 3: 5 分子の違反数が手書きの論理式と一致（通過 %d / %d）", sum(ro5Small.Pass_Ro5), nMol); %[output:7f60ba3a]
%%
%[text] ## セクション 5: 実際の薬 200 種に適用する
logSection("F02", "セクション 5: FDA 承認薬 200 種", "Foundation L1"); %[output:3704a16e]
%[text] `data/list/fda_drugs.csv`: FDA 承認薬（ChEMBL、CC-BY-SA 3.0）。ChEMBL が計算した値の列（MW、ALogP、HBD、HBA）も付いている。RDKit で SMILES から計算し直した値と比べて、同じ数かを確かめる。
fda = readtable("data/list/fda_drugs.csv", TextType="string");
nFda = height(fda);
validFda = arrayfun(@(s) emk.mol.isValid(s), fda.SMILES);
if any(~validFda)
    error("f02:fdaInvalid", "不正な SMILES がある");
end
fdaMols = cellfun(@(s) emk.mol.fromSmiles(s), cellstr(fda.SMILES), "UniformOutput", false);
fdaD = emk.descriptor.batchCalculate(fdaMols, ["MolWt", "LogP", "TPSA", "NumHDonors", "NumHAcceptors"]);
logInfo("FDA 承認薬 %d 種を読み込み、記述子を計算した", nFda); %[output:727923f6]
%[text] (a) ChEMBL の値との照合
nMassAgree = sum(abs(fdaD.MolWt - fda.MolecularWeight) < 0.05);
if nMassAgree ~= nFda
    error("f02:fdaMass", "分子量が ChEMBL の値と一致しない行がある");
end
logpAgree = abs(fdaD.LogP - fda.ALogP) < 0.01;
hasCounterion = contains(fda.SMILES, ".");   % 塩（対イオン付き）は SMILES に "." を含む
nLogpDiff = sum(~logpAgree);
if ~all(hasCounterion(~logpAgree))
    error("f02:fdaLogp", "塩ではない行で LogP が ChEMBL の値と違う");
end
nHbdDiff = sum(fdaD.NumHDonors ~= fda.HBondDonors);
nHbaDiff = sum(fdaD.NumHAcceptors ~= fda.HBondAcceptors);
logInfo("検算 4: 分子量は %d / %d 行で ChEMBL と一致（差 0.05 未満）", nMassAgree, nFda); %[output:34b91660]
logInfo("  LogP が一致しない行: %d（すべて塩。ChEMBL は塩を除いた親分子で計算した可能性が高い）", nLogpDiff); %[output:26184529]
for k = find(~logpAgree)' %[output:group:49fb3a9e]
    logInfo("    %-22s  ChEMBL %6.2f  RDKit %6.2f", fda.Name(k), fda.ALogP(k), fdaD.LogP(k)); %[output:2cc6617a]
end %[output:group:49fb3a9e]
logInfo("  HBD が一致しない行: %d、HBA が一致しない行: %d", nHbdDiff, nHbaDiff); %[output:17b84fc2]
%[text] **読み方:** LogP は ChEMBL と同じ式なので、塩以外は一致する。HBA は定義が違うと考えられ、数が合わない行が多い。同じ名前の記述子でも、出どころが違えば同じ数とは限らない。比べるときは出どころをそろえる。以降は、RDKit で SMILES から計算した値だけを使う。
%[text] (b) Ro5 を適用する
ro5Fda = emk.filter.lipinski(fdaD); %[output:083dd32b]
violFda = (fdaD.MolWt > 500) + (fdaD.LogP > 5) + (fdaD.NumHDonors > 5) + (fdaD.NumHAcceptors > 10);
if ~isequal(ro5Fda.Violations_Ro5, violFda)
    error("f02:ro5Fda", "違反数が手書きの論理式と違う");
end
nPass = sum(ro5Fda.Pass_Ro5);
logInfo("検算 5: 200 種の違反数が手書きの論理式と全行で一致"); %[output:88bde2b7]
logInfo("Ro5 を満たす（違反 0）: %d / %d（%.0f%%）", nPass, nFda, 100 * nPass / nFda); %[output:082bdb7b]
nViolMw = sum(fdaD.MolWt > 500);
nViolLogp = sum(fdaD.LogP > 5);
nViolHbd = sum(fdaD.NumHDonors > 5);
nViolHba = sum(fdaD.NumHAcceptors > 10);
logInfo("基準ごとの違反数: MW %d、LogP %d、HBD %d、HBA %d", nViolMw, nViolLogp, nViolHbd, nViolHba); %[output:009c3579]
violCounts = zeros(1, 5);
for v = 0:4
    violCounts(v + 1) = sum(ro5Fda.Violations_Ro5 == v);
end
logInfo("違反数の分布（0 から 4）: %s", mat2str(violCounts)); %[output:961aaf9f]
%[text] (c) 1 違反までなら
ro5Relaxed = emk.filter.lipinski(fdaD, MaxViolations=1); %[output:81b3fad9]
nPassRelaxed = sum(ro5Relaxed.Pass_Ro5);
logInfo("1 違反まで許すと: %d / %d（%.0f%%）。違反 0 から %d 種増える", ... %[output:group:63946ddd] %[output:70ded8a9]
    nPassRelaxed, nFda, 100 * nPassRelaxed / nFda, nPassRelaxed - nPass); %[output:group:63946ddd] %[output:70ded8a9]
%[text] **(d) 図:** MW と LogP
figure("Name", "F02 MW vs LogP"); %[output:3da8cc0a]
hold on; %[output:3da8cc0a]
passIdx = ro5Fda.Pass_Ro5;
scatter(fdaD.LogP(passIdx), fdaD.MolWt(passIdx), 30, [0.15 0.55 0.85], "filled", "MarkerFaceAlpha", 0.6); %[output:3da8cc0a]
scatter(fdaD.LogP(~passIdx), fdaD.MolWt(~passIdx), 50, [0.9 0.45 0.1], "^", "filled"); %[output:3da8cc0a]
xline(5, "r--"); %[output:3da8cc0a]
yline(500, "r--"); %[output:3da8cc0a]
hold off; %[output:3da8cc0a]
legend({"Ro5 適合", "Ro5 不適合"}, "Location", "northwest"); %[output:3da8cc0a]
xlabel("LogP（脂溶性）"); %[output:3da8cc0a]
ylabel("分子量 [g/mol]"); %[output:3da8cc0a]
title("FDA 承認薬: MW と LogP"); %[output:3da8cc0a]
grid("on"); %[output:3da8cc0a]
%[text] (e) Ro5 を破る薬
failTbl = ro5Fda(~ro5Fda.Pass_Ro5, :);
failTbl.Name = fda.Name(~ro5Fda.Pass_Ro5);
failTbl = sortrows(failTbl, ["Violations_Ro5", "MolWt"], ["descend", "descend"]);
nShow = min(5, height(failTbl));
logInfo("Ro5 を破る承認薬のうち違反が多い %d 種:", nShow); %[output:1a537a65]
for k = 1:nShow %[output:group:8569eb72]
    logInfo("  %-22s  MW %6.1f  LogP %5.2f  HBD %d  HBA %d  違反 %d", failTbl.Name(k), ... %[output:0238adf7]
        failTbl.MolWt(k), failTbl.LogP(k), failTbl.NumHDonors(k), failTbl.NumHAcceptors(k), ... %[output:0238adf7]
        failTbl.Violations_Ro5(k)); %[output:0238adf7]
end %[output:group:8569eb72]
%[text] **読み方:** Ro5 は受動拡散で吸収される小分子の目安である。大環状の天然物や抗生物質、能動輸送で吸収される薬は、違反しても承認されている。通過は「飲み薬になる保証」ではない。
%%
%[text] ## セクション 6: まとめ
logSection("F02", "セクション 6: まとめ", "Foundation L1"); %[output:23b82ab0]
logInfo("1. 記述子は構造から決まる数。分子式からの手計算、-OH・-NH の数え上げで検算できる。"); %[output:33cc4d4d]
logInfo("2. 同じ名前の記述子でも、出どころ（計算式）が違えば数が違う。LogP と HBA で確かめた。"); %[output:9047d8c1]
logInfo("3. Ro5 は 4 つの比較を足しただけ。手書きの論理式で再現でき、通過は保証ではなく目安。"); %[output:2e2a7f93]
logInfo("4. 塩は SMILES に対イオンが付く。親分子で計算した値とは、LogP がずれる。"); %[output:9a0b7e65]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:88826142]
%   data: {"dataType":"text","outputData":{"text":"[12:31:24][INFO]  --- F02 | セクション 0: セットアップ  [Foundation L1] ---\n","truncated":false}}
%---
%[output:12d31378]
%   data: {"dataType":"text","outputData":{"text":"[12:31:24][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:6b9cac21]
%   data: {"dataType":"text","outputData":{"text":"[12:31:24][INFO]  F02: セットアップ完了\n","truncated":false}}
%---
%[output:63ed3ca9]
%   data: {"dataType":"text","outputData":{"text":"[12:31:24][INFO]  --- F02 | セクション 1: 記述子と手計算の照合  [Foundation L1] ---\n","truncated":false}}
%---
%[output:5e86ec9c]
%   data: {"dataType":"text","outputData":{"text":"        Name         MassHand    MassRdkit    HbdHand    HbdRdkit     LogP      TPSA     HBA\n    _____________    ________    _________    _______    ________    _______    _____    ___\n\n    \"ethanol\"         46.069      46.069         1          1        -0.0014    20.23     1 \n    \"aspirin\"         180.16      180.16         1          1         1.3101     63.6     3 \n    \"ibuprofen\"       206.28      206.28         1          1         3.0732     37.3     1 \n    \"caffeine\"        194.19      194.19         0          0        -1.0293    61.82     3 \n    \"paracetamol\"     151.16      151.16         2          2         1.3506    49.33     2 \n\n","truncated":false}}
%---
%[output:4cdf0166]
%   data: {"dataType":"text","outputData":{"text":"[12:31:28][INFO]  検算 1: 分子式、分子量（差 0.0000 以下）、水素結合供与体が手計算と一致\n","truncated":false}}
%---
%[output:136bce97]
%   data: {"dataType":"text","outputData":{"text":"[12:31:28][INFO]  --- F02 | セクション 2: まとめて計算する  [Foundation L1] ---\n","truncated":false}}
%---
%[output:2d7ce039]
%   data: {"dataType":"text","outputData":{"text":"[12:31:28][INFO]  検算 2: batchCalculate は 5 分子で 1 分子ずつの結果と一致\n","truncated":false}}
%---
%[output:811a532b]
%   data: {"dataType":"text","outputData":{"text":"[12:31:28][INFO]  --- F02 | セクション 3: 記述子の意味  [Foundation L1] ---\n","truncated":false}}
%---
%[output:03b70f02]
%   data: {"dataType":"text","outputData":{"text":"[12:31:28][INFO]  --- F02 | セクション 4: Ro5  [Foundation L1] ---\n","truncated":false}}
%---
%[output:94535b71]
%   data: {"dataType":"text","outputData":{"text":"[12:31:28][INFO]  lipinski: 5 \/ 5 row(s) pass Ro5 (MaxViolations=0)\n","truncated":false}}
%---
%[output:435c624b]
%   data: {"dataType":"text","outputData":{"text":"        Name         MolWt      LogP      NumHDonors    NumHAcceptors    Violations_Ro5    Pass_Ro5\n    _____________    ______    _______    __________    _____________    ______________    ________\n\n    \"ethanol\"        46.069    -0.0014        1               1                0            true   \n    \"aspirin\"        180.16     1.3101        1               3                0            true   \n    \"ibuprofen\"      206.28     3.0732        1               1                0            true   \n    \"caffeine\"       194.19    -1.0293        0               3                0            true   \n    \"paracetamol\"    151.16     1.3506        2               2                0            true   \n\n","truncated":false}}
%---
%[output:7f60ba3a]
%   data: {"dataType":"text","outputData":{"text":"[12:31:28][INFO]  検算 3: 5 分子の違反数が手書きの論理式と一致（通過 5 \/ 5）\n","truncated":false}}
%---
%[output:3704a16e]
%   data: {"dataType":"text","outputData":{"text":"[12:31:28][INFO]  --- F02 | セクション 5: FDA 承認薬 200 種  [Foundation L1] ---\n","truncated":false}}
%---
%[output:727923f6]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]  FDA 承認薬 200 種を読み込み、記述子を計算した\n","truncated":false}}
%---
%[output:34b91660]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]  検算 4: 分子量は 200 \/ 200 行で ChEMBL と一致（差 0.05 未満）\n","truncated":false}}
%---
%[output:26184529]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]    LogP が一致しない行: 4（すべて塩。ChEMBL は塩を除いた親分子で計算した可能性が高い）\n","truncated":false}}
%---
%[output:2cc6617a]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]      CARBACHOL               ChEMBL  -0.21  RDKit  -3.21\n[12:31:43][INFO]      VALPROATE SODIUM        ChEMBL   2.29  RDKit  -2.04\n[12:31:43][INFO]      CROMOLYN SODIUM         ChEMBL   2.11  RDKit  -6.55\n[12:31:43][INFO]      AMPHETAMINE SULFATE     ChEMBL   1.58  RDKit   0.92\n","truncated":false}}
%---
%[output:17b84fc2]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]    HBD が一致しない行: 3、HBA が一致しない行: 27\n","truncated":false}}
%---
%[output:083dd32b]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]  lipinski: 176 \/ 200 row(s) pass Ro5 (MaxViolations=0)\n","truncated":false}}
%---
%[output:88bde2b7]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]  検算 5: 200 種の違反数が手書きの論理式と全行で一致\n","truncated":false}}
%---
%[output:082bdb7b]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]  Ro5 を満たす（違反 0）: 176 \/ 200（88%）\n","truncated":false}}
%---
%[output:009c3579]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]  基準ごとの違反数: MW 14、LogP 11、HBD 4、HBA 9\n","truncated":false}}
%---
%[output:961aaf9f]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]  違反数の分布（0 から 4）: [176 13 8 3 0]\n","truncated":false}}
%---
%[output:81b3fad9]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]  lipinski: 189 \/ 200 row(s) pass Ro5 (MaxViolations=1)\n","truncated":false}}
%---
%[output:70ded8a9]
%   data: {"dataType":"text","outputData":{"text":"[12:31:43][INFO]  1 違反まで許すと: 189 \/ 200（94%）。違反 0 から 13 種増える\n","truncated":false}}
%---
%[output:3da8cc0a]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aey9C3hex3nf+QIf7iQgXgRAgCSLpm3ZlkVLcuSStS3KThTHdso2dRStQ3e9bJpnn+7TfeLarp7WddLtxkzSLRN5k168bb1J4zSso9w2ZuuLHMdxEsvWxZZTWIklm9QFFAVRFEmBBEgQtz2\/Aw44GJzvfjvn4M+Hf8zMO+\/MvO9\/Dr55MWfO+TqX9U8MiAExIAbEgBgQAxljoNP0TwyIATEgBsSAGKiSAam3mwEFMO2eAY0vBsSAGBADYkAMVM2AApiqKVMDMSAGxED7GZAFYmCjM6AAZqNfAfJfDIgBMSAGxEAGGVAAk8FJk8lioP0MyAIxIAbEQHsZUADTXv41uhgQA2JADIgBMVADAwpgaiBNTdrPgCwQA2JADIiBjc2AApiNPf\/yXgyIATEgBsRAJhlQAFPTtKmRGBADYkAMiAEx0E4GFMC0k32NLQbazMDOnTsNVGuG38blSatBtWM2Qx97m9Gv+hQDYqAIAw0UK4BpIJnqSgxUygALZxJoX0xOXQh0Q1klZdqBY8eOGXBtkJEnDeHkpElw\/ZA6oOfyLnUy0lJg\/ErqQ71y5VJ9lqoL+y2lW0kd\/SWhkrbSEQNiwEwBjK4CMdAmBtyC7qfOFF9GnoXO1bkUWbE6p0OKngNlB9qSp86lTkYaAh1k6JNSDoGceuR+6ufRob4SuHahbjF5qJf2MlyEyItvKeVeZuWIAQUwOZpMuZJfBljkal3YaAtghz5AUt7p+HXoAmSAPHqklJNAfZIcWVJdqb5o00xgjz8+edDMMdW3GBADjWFAAUxjeFQvYiATDLBgA4wldaDsw8ldSh0LO2XyLvVlyAEyUoAeIA\/8OsrAr6fsg7qwDWXkTo88MsqkfhlZJaAdoC2opE2oQ3sffr2TWyQkHyX6LwbEQJ0MKICpk0A1FwO1MsBC5qOafmjnFlpSypW0Rw+gSwrIh0Dug3rGIfURymjjyygD14Y6v+zkzUoZizHL9Y8OKKdXrN6NQx8OyNAn9WXkkQPqQvj16AhiQAwkM6AAJpkXScVA0xlgofLR9AHN4gO7jMlYpIB8COQ+wnoWXWQuJQ9oQwpcnhQgA36ecjuB\/c22h\/4ZB5D3\/aUcwq9XXgyIgeIMKIApzo1qxEAqGWAhxDBSB1cmTQJ6LJSkAB1SB1eHHDi5S53MpeiTJ0WHPGmIYnL0qKsE4RiUK2lXTgcbGtVXqbHcOK0Yq5QdqhMDeWNAAUzeZjTN\/si2mhlwi6DrgMUwhKsrlbo26Lg8KeUQyEEoD8tOh9SHr+fLXd7V45vL15rSJ\/2Q0gepX0bWTmCLQzvt0NhiIE8MZDqA4QMhnAxkoF552F5lMdBKBriGfbAg1zo+\/VTSHh10k8ZBTn2xOl+OLnD6pJSBr+fy1Lt8sRQd2pMW06lWTl\/0WU079EPQ3vXl1yGjDpB3QAeZIAbEQH0MZDaASfoQQJb0IXFZHt\/\/J+8oI5+k7+qVioFmMcB1V6xv6kL4utT5ZZevVM5179qEqd8HegAdX04ZuQNl4MroAmQOlIHTIXV1xVL0\/bp6y35fLk+f2BLC1fspuklwOmGdL\/f7R486l5IXxIAYqJ6BzAYw+uWvfrLVQgzAAL87gHwxUO\/D1\/PlLk+9n6cMkJE6UHZwsnanzh4\/bbRNzey70baqPzGwnoF0SjIbwKSTTlklBsSAGBADYkAMtIIBBTCtYFljiAExIAbEQM0MqKEYSGJAAUwSK4Hs+PHj5mNhYcEEcaBrQNeArgFdA1m4BoIlLTdFBTBlppLA5d5777W9e\/eu4uDBgzY5OZlpPPXUU\/b4448badZ98e3HH\/mVnWszG\/NVG5959a2Vfp147DE7\/e\/+nZH6v+fNyLfSr2bYX6xP\/Hr66afjP7rLLHeZq1YAU2bKCGAeeughO3TokB0+fDjGgQMHbGxsLNO4+uqrrbe3N9M+JM2B\/MrWdZnX+eLazKtvrfRrJPp83v7FL9rIyEjTP6ta6RfXR6uAX\/Pz8xGT+fufqwCGk\/7ucUXybrrIVyN37fx09+7dtmfPnhg7duywvr6+TKO\/vz8OYLLuR2h\/Hv3CR\/mVvd83zVlj5qxQKFhf9HnF70Ezkef56urq8pez3OQzHcAQmIQzgQzUKw\/bqywGxIAYEANiQAykh4FMBzDpoTHPlsg3MSAGxECbGNi1y+zIEYvuIbXJAA2bZgYUwKR5dmSbGBADYkAMiAExkMhA6gOYRKslFANiQAyIATEgBjY0AwpgNvT0y3kxIAbEgBjIKQO5d0sBTO6nWA6KATEgBsSAGMgfAwpg8jen8kgMiAEx0H4GGmHBxITZvn1mJ082ojf1kTMGFMA0eEJ58V0WMDU1ZaAdtjaYcnUnBsSAGBADG5ABBTANnHSCgfBrB\/yvIEhT\/gd\/8Aft\/e9\/v5G22q6f\/MmfjL9bqoHUqysxEDKgshgQAzlnQAFMAyeYACb82gH39QPtTHExHD9JFupQrlQP3UrwwQ9+0OCIfgUxIAbEgBgQA7UyoACmVuZKtPO\/dsB9\/UAl6f79+y1EuXaV6PNmYvToixRgPqkDdSGo89uG9bWU4Yaxcw85KAbEgBgQA01lQAFMU+m90vnZC4v22IkLq7hSszZHwOCD73Baq7G+5Ouvr12RoEMuKXUy6h0Y18lJKbs6pWIgzQxcOvr1NJsn28SAGGgQAwpgGkRkqW4IXn79m2fsDx+fXsV9f3HKnjpzqVSzdXUEEQ5+ZYLMr16TRxeBn7q8k1N2QQt54JfRE8RAGhkgeHnpk3cbaRrtk01iQAw0jgEFMI3jMrEnF7yQ+gqUCWh8GXmCBR8EDk5O3gEd5CBJhtwBXeDK6JMnBeQdKAPKpA5+mbwgBtLGwOLpSTv3wK\/EZrk0LuiHGBADuWSgOQFMLqmqzakzFxeNYCWpNXJuK\/l1LmAg9eXF8pXohToumCEFYd\/IiiHUVVkMpIUBdl0A9pBeeOR+soIYqIsBrqW6OlDjpjGgAKZp1K50\/PTp0reJCGJWNGv7SaBRbUsX0JCCpPbIQyTpSSYG0sDAyu7LfWtMOfs7H1pTVkEMVMsAwUurb0lWa+NG1lcA0+TZ39JfKDnCjm09ResJIFyA4vKUAWUaklIG5JEJYmCjMTD76P22eGZyndtnP6MgZh0pWRLs2mV25IjZyEjLrV4JinVLsuXEVzGgApgqyKpF9bbxfisWxCB\/5dYrAUxSAOLLyDv4tiTJ\/HoX3JAi91OXR+4DeQi\/XnkxkBYGWGjOP7B298XZdoHA5vT6wMbVKw0ZUNkxwO4LoEyqW5IwkS7kLoBxi25Ic7XysH095Z\/6ga3rmhO8JMnXKTZAQIBDN6TFQL1DMR3kTkepGEgLA+VuFZWrT4sfsiM9DBAUnwuCYl1H6ZkfZ0muAhiCFBZZQN45SR4ZIF9O7uoblRKs\/PwPj9rffcOQvWPnpjj98NuuLroz06hx1Y8YyBoD1drLX8agVDvqQSkd1YkBnwHdkvTZSG8+VwFMemlesYzbSe941WYjXZHopxgQA\/UwwF\/K\/bffY+Uwd\/TBeoZR2w3EANeUbklmY8IVwLR4ntrxfgp2ncrB0YCey7s0Sebq\/LRSPb9NuvKyJmsM9L\/5Htvyvk+UxeA7P5I112Rvmxgod6uoXH2bzN6QwyqAaeG0s41NZE+aNCwBQIgkPV9WiT63znzQ3i+TRwbI0yd5UuDnXRmZD+R+W79OeTEgBsRATQxMTJjt22d28mRNzatt1PncY7b0zCMlm\/H5DUoqqbIlDOQqgHELKItpo9njm6YdFhYWLAmlxmRb0u2+uDTUp4wPPirxxdenj1KgP\/RL6bj6pNTJ\/PZ+n9RT9uuT8kn8SZZ8XYkX8bJRr4Hl5WUDC\/PziZ+5jeZl8cxx6771vWUx88SftcSeRvmX9BmcB1muAhgmhAUUkG8k9u\/fb3v37o1x8OBBm5ycXIepqamiQxKxAxRIa3kkj8DAgX4ckmSuzk\/RgxtS5C4lnwRX76cujz554PokD\/wyekl4\/vnn1\/GXxGm1MoJM5qHadmnXl1\/rf980Z+3hpJXX4okTJ+zChQtG2uz5xq\/nttxmZ3b\/jJ1764dL4uzr72nK51czfMSv6enppI\/hzMu8ACbzvhiLZ7O8OHTokB0+fDjGgQMHbGxsbB22bNmSODy7L+F907DsGuKDD4IB6pCRd6CMHCTJkPtAHz1fRhm5L6MMnAwd8qSAvANlQJnUwS+TT8Lw8PA6\/pI4rVY2Ojpqzeq7WlsaqS+\/1v++NZLfZvSlOat\/zrZv3269vb02MjLSlM8Lf97zPF8DAwNJH8OZl+UqgGEBZfEF5N3skEcGyJeTu3o\/3b17t+3ZsyfGjh07rK+vLxF+G5cP3yfg5ElvCcU+B6dXKkW3VD11od\/IHGhPvV92eVJXRwqQ+UBWDL5emC\/GX73y\/v7++AOv3n7S1l5+Jf++pW2efHs0Z42Zs0KhYH3R77XPbTPydc1XkfWgGXZW2yd+dXV1hR\/BuSjnKoBhRliQAXkfyIAvI48MkG8G2H3hbaBJfSPndlJSXaUygodyuuX8K1Xv6khB0ljIQyTpSSYGxIAYEANioFEM5C6AaRQxjeqn2K0i13+5A70uQCFAIO9AmT5IQxlyQQyIgQ3DgBwVAxuSAQUwTZ72Lf\/TJ2zkn3+jKKh3JhCMuLxLfRl5B1dPmiRDXgsIhuiPlPZ+6vLIfSAP4dcrLwbEgBgQA2Kg0QwogGk0o0F\/hW3XWzkETZpeJEApNoirIy0Gv20xHeS+nvI5ZkCuiQExIAbawIACmDaQriHFgBgQA2lnoN7zeWn3T\/ZlnwEFME2YQ567F45bEgdNoFtdigEx0GAGCF5e+uTdRtrgrtWdGGgYAwpgGkal2XXXXWc8bu2\/9M69\/E7pyksA4QaO4KqB1KsrMSAGGsQAT066hwtc2qCuq+9m1y6zI0fMRkaqb6sWuWdAAUy9U+y1Z1H2X3jnXnyXxvTXf\/3X7b777rNPf\/rT8cv5WmkjHHm0KSsGxECKGGDXBWASaS1vDaetIAaazYACmAYzTBDjXniX9vSWW26JX8zXajvhqMG0qzsxIAYawMDK7st9a3oq9yqINcoqiIEqGKhXVQFMvQyqvRgQA2IgJwzMPnq\/LZ6ZXOdN0lvD1ylJIAZazIACmBYTruHEgBgQA2lkgN2X8w+s3X1xdvLWcOpdOR+pvMg6Awpgsj6Dsl8MiAEx0AAGyt0qKlffABPWdzExYbZvn9nJk+vrJNnwDCiA2fCXgAgQA2KgHQykaUwO64JSNlEPSumoTgy0kgEFMK1kW2OJATEgBlLIALeH+m+\/x8ph7uiDKbReJm1UBhTAbNSZl98bnAG5LwauMND\/5ntsy\/s+URaD7\/zIlUbKiYE2M6AAps0ToOHFgBgQA2JADIiB6hlQAFM9Z2rRAAbUhRgQA61jQGdXWse1RmodAwpgWse1RhIDYkAMtJwBgpc0fq8RdrWcDA2YKwY2vtaFZAAAEABJREFUaACTqzmUM2JADIiBRAY4nOu+z8iliYotFhK8pDGoajENGq5OBnIXwOzcudNAyAsyUKk81FNZDIgBMZA1BggUAHaTpuF7jdIaVMGRUAEDKVLJVQBDgHLs2DED5B3P5JEB8uXkrl6pGBADYiCrDKwECmvfrNuWl9EFBBJIAcSkaQiqsEXIHgO5CmCyR78sFgNiQAw0h4E0fq9R1UHVrl1mR46YjYw4kpSKgVUGFMCsUqGMGBADYiAfDBAopPF7jdIYVOVjxjemF7kKYNwtIm4Tkd+YUyqvxYAYaBoDGem43K2icvXNcDOtQVUzfFWfrWEgVwGMC1wIXsg3ksLjx4+bw8LCggniQNeAroE0XgOcKwGlPv+on33iz1v6OVYuaKI+jXzmwaZS10KW63IVwDRzIvbv32979+6NcfDgQZucnMw0CMampqYy7UPSHOTcL81Xhn7v2nUtTj35LVt83bvL4qVvP1DT9VSLX89947NG0FTqM5p69JJ+r1shq8WvVthV7xj4NT09XYr6zNYpgKlw6g4dOmSHDx+OceDAARsbG8s0RkdHbXh4ONM+JM2B\/MrWdZnX+eLabJdvI+\/4B3b13\/u3ZTH8dz5W0+9\/LX5tLVyMvyiy51V\/M\/7EJU364sih6e\/VZBN814ta\/Kp3zFa0x6+BgYGY97z9yFUA424dcfuIvJss8sgA+XJyV++nu3fvtj179sTYsWOH9fX1ZRr9\/f3W29tbnQ8Z8Fl+Zeu6zOt88fmQV99q8Wvob+63wXd+2P9ITfziyK3v+adrP5O+9z3r+4mfsL5oBwFOm4la\/GqmPY3qG7+6urrWcJ+XQq4CGCaFAAWQ94EM+DLyyAB5QQyIATEgBprDALeIAL2T6v0vMCHUw0CWAph6\/FRbMSAGxIAYaBMDPIF07oH0vVSvTXRo2AYxoACmQUSqGzEgBsSAGEhmQO9\/SealddJ8jqQAJp\/zKq\/EgBgQA6lggN2XNL5ULxXkyIi6GFAAUxd9aiwGxIAYEAOlGOD9LvXUl2qruo3NgAKYjT3\/8l4MiIEGM8AB1QZ3mdnu4AKUcoB6UEpHdWIgiQEFMEmsSCYGxECOGGidKyzEL33y7rIvbWudRe0didtHSe97CWVzRx9sr6EaPZMMKIDJ5LTJaDEgBtLGAIv1uQd+JTbLpXFhA\/\/of\/M9ie972fK+T6yRD77zIxuYJbleKwMKYGplTu3EQIUMSG1jMMDuC8Bb0tlH7icriAEx0CQGFMA0iVh1KwbEwMZhgJeyhe85mfujj24cAuSpGGgDAwpg2kB6a4fUaGJADDSTAXZbeNJm8czkumG6v\/wL62QSVMHArl1mR46YjYxU0UiqG4UBBTAbZablpxgQAw1nwD\/3ktR54buft47p55OqJBMDYqBOBpoewNRpn5qLATEgBlLLALsvoJSB7M6UqledGBADtTGgAKY23tRKDIiBDc7Ayu7L2u\/3SaKEAAck1UkmBkowoKoyDCiAKUOQqsWAGBADSQwU+36fwtbrjfecdN\/6Xlt83bvjvN5zksSgZGKgPgYUwNTHn1qLATGwARlg96XY9\/twmHfwnR+2zXcfsvkf+licDmbxPSdpmNeJCbN9+8xOnkyDNbIhZQwogEnZhMgcMSAG0s9AuXMt5erT76EsFAPpZ0ABTPrnSBaKgY3IQGp95jwLKGUg9bptVIoh1YmB+hnIVQCzc+dO8+HT4+S+jHwxOXWCGBADYiBkgNtHnHEph6VnHgmbqiwGxEADGchVAHPs2DFz8DkiSHFy8q6OfJLc1SvdwAzIdTFQhIFKv9+n\/wc\/WKQHicWAGGgEA7kKYBpBiPoQA2JADIgBMSAG0s9ALgMYt7OSfvqLWqgKMSAGxIAYEANioAQDuQxgSvirKjEgBsSAGBADYiAHDCQHMDlwrNEuHD9+3BwWFhZMEAe6BnQN6Bpo7jWwvLxsYGF+Xp+5daw7jV4P09Jf7gKYZt0+2r9\/v+3duzfGwYMHbXJyMtMgGJuamsq0D0lzIL+ydV3mdb64NvPqWyv9OnHihF24cMFI4bSZaJRfzbSxlr7xa3p6Oi0xR0PtyF0A01B2vM4OHTpkhw8fjnHgwAEbGxvLNEZHR214eDjTPiTNgfzK1nWZ1\/ni2syrb630a\/vb326d\/\/2\/28iuXU3\/rGqlX1wfrQJ+DQwMeKtZfrIbIoDhUWl2ZgB5N33kkQHyTp6U7t692\/bs2RNjx44d1tfXl2n09\/dbb29vpn1ImgP5la3rMq\/zxbXZHt+aP\/\/yq\/kcc\/00CsxXV1dX0rKWeVnuAphigQhyEM4YMhDKVRYDYkAMiAExIAbSy0DuApj0Ui3LxED+GZCHYkAMiIFWMaAAplVMaxwxIAbEgBgQA2KgYQwogGkYleqo\/QzIAjEgBnwG+FJJv6y8GMgTAwpg8jSb8kUMiAExcJkBgpeXPnm3kV4WZS+ZmDDbt8\/s5Mns2S6Lm86AApgGUqyuxIAYEANpYGDx9KSde+BXYlNcGhf0QwzkiAEFMDmaTLkiBsSAGIABdl2Ay1945H6yghhIKwM12aUApiba1EgMiAExkE4GVnZf7ltj3Nnf+dCasgpiIA8MKIDJwyzKBzEgBsTAZQZmH73fFs9MXi5dSc5+RkHMFTaCnIqZZEABTCanTUaLATEgBtYzwO7L+QfW7r44rQsENqfXBzauXqkYyBoDLQ1geGV\/NcgambJXDIgBMVADAw1rUu5WUbn6hhmijsRACxhoaQCDP7y2vxKgK4gBMSAGxEBlDHBoF5TSph6U0lGdGMgKAy0PYLJCjOwUAxuGATmaCwa4fdR\/+z1WDnNHH8yFv3JCDLQ0gGHnpVLKq9GttE\/piQExIAbyykD\/m++xLe\/7RFkMvvMjeaVAfm0wBloawDhuKzkH43SV5p4BOSgGxIAYEANioGoG2hLAsLtSDlV7ogZiQAyIATGQLwZ27TI7csRsZCRffsmbhjDQlgCmIZY3qhP1IwbEgBgQA2JADGSOgVQEMOEtpcyxKIPFgBgQA2JADGwwBtrtbtsDGIKX8HYSsnYTo\/HFgBgQA2JADIiB9DLQ9gCm0dQQ\/ICwX2SgUnmop7IYEANiQAykiQHZstEZyFUAQ4DidnPIu8klX43ctVMqBsSAGBADbWRgYsJs3z6zkyfbaISGTisDuQpgfJIJWPyy8mJADIiBRjKgvsSAGGgvA20PYAg02CHxgaxWWlw\/tbZXOzEgBsSAGKiMAX0tQWU8Sas5DLQ9gMEtAhYfyGqF64dAptY+1E4MpJ8BWSgG2ssAwctLn7zbSNtriUbfqAykIoAh2AiRtgk5fvy4OSwsLJggDnQN6BrYqNdAx7nn7dwDvxJ\/TJM2i4fl5WUDC\/PzbfnMnX3iz9sybqP5jCcqhz\/aHsAQuLhdEz9NG9f79++3vXv3xjh48KBNTk5mGgRjU1NTNfuQVv\/lV7auy7zOF78fefUNv85O\/IktPfNI\/DHNDsyJL\/2HpnyWnDhxwi5cuGCkcNpM4Jf\/mfjcNz5rL\/+n9xlpM8dtdt\/4NT09Hc9V3n60PYDJCqGHDh2yw4cPxzhw4ICNjY1lGqOjozY8PJxpH5LmQH5l67rM63xxbebVt2sGlm3bE7+35qO7+8u\/2JTPku3bt1tvb6+NjIw0pX\/mycGfr5HeBet77NOxj6ROJ4spfg0MDMS+5O1H2wMYdl3YhamO2GRt1xf9kXda5JEB8uXkrt5Pd+\/ebXv27ImxY8cO6+vryzT6+\/vjD4as+xHaL7+ydV3mdb64LvPqW+G7n7Pu2Rf9j8c4f\/H\/+2hTPhMLhYL1RZ9XcNpM+PPV+dxjqztM7DQtT3zWmjl2M\/vGr66urniO8vaj7QGMI5TgwoeTV5sSoICwHTJQqTzUU1kMiAExsNEZWDw9aecfuC+RhguP3m\/UJ1ZmSIgP5wIfz\/7OhzLkQRlTc1Td9gCGoIXAIkSOOJYrYkAMpIABzmqkwIxMm1BuIS9XnwXnZwnEzkyuM\/XsZxTErCOlzYK2BzBt9l\/DiwExsAEYIHjRI7\/1TTQcglK9UA9K6FRXtWuX2ZEjZiMj1bWrUZunqy7+ya8lts7LDlOicxkVtj2AOXbsmLELk1H+ZLYYEAMpZ2DllsCVR35Tbm5qzYPH\/tvvse5b32uLr3u3kU\/C3NEHU+tDOcM4jFxKJw87TKX8y1pd2wMYF7yQ+sgakbJXDIiBdDLAjgDAuktHv24XHrmfrFAlA\/1vvse2vO8TtvnuQzb\/Qx+LU8ohBt\/5kSp7Toc6B3dBKWu4jkApHdW1joG2BzDswCShdRRoJDEgBvLKALsGOpCZ19ltrF8XTz5VcmfJ7TZleYepsYy1v7eWBzDssrTfbVkgBtrCgAYtwkCz\/qrVgcwihEu8joGe295bcmfJ7TRldYdpncM5ELQ8gGG3hSAG5IA\/uSAGxECdDLBtzxtPGx3EsPuS90d+66RezcVAphloeQADWwQxgCAGIBNawICGEAMpY6Bj+nnreuTXY6v4Tp0406Af5Q5clqtvkBnqph4GJibM9u0zO3mynl7UNqcMtCWAcVwSxACCGODkSsWAGNgYDPCWU3Zg8JYdmEYdsKUvQL\/FQD0oVi+5GBAD6WaglQFMUSYIYgBBDCiqqAoxIAZywwC3eJp1wJa+3aHLUqkOZObmcpIjG5CBVAQwjneCGKAgxjGiVAzkl4FmHrB1j\/y6g5fFUh3IzO\/1lS\/P5E0SA6kKYJyBBDEur1QMiIH8McAOiQ7Y5m9e5ZEYaCUDbQ9gknZbkmStJEVjiQEx0FwGyh2gLVffXOvUe8iAymIgjQy0PYBht8UPWMiHsjQSJ5vEgBiojQEOzoJSrakHpXRUJwbEwMZmoO0BjAKW+i5AfcjXx59at54Bbh+5g7XdJb5X58oB29bbqBHFgBhIPwNtD2DST1F6LSR4eemTdxtpeq2UZWJgLQP+AdtS36ujA7ZreVNJDIiBtQy0PYBxt4tcinluV4a8kMwAf8W6F3+5NFlT0noZUHsxIAbEgBhIHwNtD2CghODFpeQB5WpB4OPDb+\/kvox8MTl1aQa7LgAbSRv1AjD6E8SAGBADYkAMpJ2BlgYwBAuVElKNrt8nwY+Dk9OXk5EvJ3f16UjXW7Gy+3Lfmgo9tbGGDhXEgBjIAwO7dpkdOWI2MpIHb+RDgxloaQDTYNs3bHfNfAHYhiVVjosBMSAGxECmGCgbwDTaG3ZAKkGt47q+a22f9nbsvugFYGmfJdknBsSAGBADzWagpQGMu41TaVqL865vApla2qe9TblbReXq0+6f7BMDYqA9DJy9sGigPaPnclQ51WQGWhrANNkXI3hp1hgXn33WLj7zTIzlqSkrhoWFBQtRTDdJHral7PQWJv7CFia+Zp2zS0XBgd7ZJ\/58jQ2uvZ92vviiAV9GnvFCIK8UYVvKlbZFD\/0QyCtF2JZypW3RQz8E8koRtqVcaVv00A+BnLkC5EshbEu5lAqRYukAABAASURBVH5Yh36IUKdUOWxLuZQ+PgF00E0CdZWgnrb0n9QeGXWVAN0Qzrda29NfJW3RQTcE8krw8Deftl\/+s5MxfvaLz9uXv39u9TMkbI9PIJSHY1MOdUqV0U9CqTZ+XT1t6SepPTLqKgG6ISpp53TCtq7s6sulTt9PacNcNWtdbHe\/uQpgmrnr8uwP\/7A9eNNNMb5355124f3vT8Tk5KSFKKabJA\/bUnZ68z\/9v9lVX+spicXXvdte+vYDa2xw7f300gc+YIMf+pCR+nLGC+HXl8uHbSmXa+PXox\/Cry+XP378uE1FAabfR7k2fr3fzuX9+nJ518ZPy7Xx6\/12Lk8985Q0X9T5cG381K8vl\/fbuXy5Nn69a+Onfn2Y9\/3y2\/j5sE2xst\/G5YvpJsldmzBN0k2She24FiuZM9dX2N6VXX251OmvptFnUbk21L94z\/tt0z\/8KZuZmVnFf\/sfL9jvPfxM\/DmCjg9\/zny5P67L+\/Xl8q6Nn77wx39sS7t22cWf+InEz1u\/T7+dy\/v15fLMV\/jZQT\/l2rl6dEO4ukrSsK0rV9IWHafvp8iZr94\/+IN2xxpNGT9XAUxTGLrc6cinPmW3feELMa77rd+y3vvuS8TY2JiFKKabJA\/bUnZ6Pf\/xv1j3pz9bElf\/vX9rw3\/nY2tscO39tOOXfslmPvYx6zp0aI0fjBfCb1cuH7alXK6NX49+CL++XH50dNSGh4fL+l+sn3BsysV0k+Toh0jSKyYL21JGt9h8UecD\/RB+fbl82JZyuTZ+Pfoh\/Pow7\/sVtnPlsE2xstP302K6SXK\/nZ9P0k2S+W3Icy0m\/Y4ltUVGmyRQVwlqaXvhFw7Z\/e\/\/WfvKT\/+cDQwMWH9\/fwzyE9P98e9ROLY\/Z35dLeOXa799+3brjP5w7Pm5n1vzOeW3c\/l6x2e+3GfHttmnYt\/p0\/VfLkU3RLk2fn3Y1pV9nVJ5p++n6DNf83fccXkly1eSqwCGW0jswgDybqrIIwPky8ldvZ9uiS6ArZcx8Df+hhVuuSURfX19FqKYbpI8bEs5Sa+YDP0Qibq33moLr3\/9Oh\/CtpQT26fUfz6Ae3t718xBluyH7xCx\/UXmK67z5iJsSznUKVVGP0Qp\/bDOa7s6B6HOmrLnV1JbZGv0PV9DObohQp1S5bCtK5dq49c5fZdyLSb9jvlt\/LxrF6a+Tql82I5yKX1Xd3LnTQYKhYJ1dXXFIA8uLnev+4woeHPm+iBlvBDIK0XY1pU7hoaMMcv14\/T9tFwbv5754rOj87nHbPY3\/mcjpS9fp1Qe3RCl9MO6sK0rh3rFyk7fT2PdaL6Woj\/q\/PUsL\/m2BzAEFUlkFpMn6foyAhTgy8gjA+R9IAO+THkxIAbEwEZgYEt\/oaib1IGiCjms6Dj3vLk3m7s0h27mxqW2BzC5YVKOpIsBWSMGxEBFDLxj56ZEvdvG+hLleRay67L0zCOxizwQoTecx1Sk9kdLAxh2VULATJIMuSAGxIAYyAMDPJ4MknxBDpLqWiF7x6s2mx\/EsOtCGXkrxk\/LGB3Tz1vXw7++xhy9lmINHakrtDSAwXt3u8alxWTIMwyZLgbEgBiIGfjK0fN231+civEvvvSCUY4roh\/ki9VF1S37T7Dy8z88ah9+29UxKLds8CoGYlekCvWqVC99+w+s49zUujZnP\/OhdTIJ0sFAywOYdLgtK8SAGBADzWfgr08v21efvrBmoK8cm4mDmMdOXDDyfiVlghpf1so8uy+tHK+asQheXvrk3UZaTbtKdPWG80pYapVO5eMogKmcK2mKATEgBipmYPrSsn3pmaVE\/S88ed7+8PHpxDqCmMSKDSwkwHCHal3aSDrK3SoqV99IW9RX5QykIoDhDAwmhykyQQyIgfwx0Iy\/orPG0tzCclGT23kmpqhRbazgegGYQNrIw7X0B+gbJIF6kFQnWfsYSEUA487DhGn7aNHIYkAMNIsBFoJm3Qpols219DvU01G02ehgl\/V2JddzGwcUbbyRKnbtssXf\/Pd27tv\/ZY3XjdwRYXen\/\/Z7rPvW9xpvMiefhLmjD66xQYX2M5CKAKb9NMgCMSAGWsEAi4W7BeDSVozbrjF2X5McpPCIMk\/6rLfLjLok+UaVzT56vy2emVznfqMO1\/a\/+R7b8r5P2Oa7D9n8D30sTimHGHznR9bZIEF7GWh5AJN0myhJ1l5aNLoYEAPNYIDdF0DfpLOP3E82d+AWEGdgdo912p07+lf9Y2eFwIWnfGJ472Dx61YbbPAMAe\/5B+5LZOECgc3p9YFNorKEuWSgpQEMt4hCwGqSDLkgBsRAaxlo5mgsRueCxWjujz7azCHb0jdPEfFo9K8+eMZ+7bFF6ywUrNgjygQxxeraYnzKBi13q6hcfcrckTkNZqClAUyDbVd3YkAMZIiBYrcCur\/8CxnyorSpiY9GHz0fPzbNDkux1qXqirXJu5wdOlDKT+pBKR3V5ZeBtgcw7L4k0VtMnqQrWV4YkB95ZYDdl2K3Agrf\/bzxFtRG+s4tHNDIPsv1xXj+o9HLy1eeMmrGo9GMB8rZldV6rpnNV99hw1\/ptc033W1JB2uR6XBtVme4frvbHsC48y\/1u6IexIAYSCsD5bb6y9VX45e7hcNtnPDNt9X002jdRgYbafWxHs7gB7g+OFw7+KMfs67xN9jg3\/pYfNA2PFhLWYdrHWMbL217AJMmymWLGBADjWeALX5QqmfqQSmdSuoSb+FcfvNtJe3r0Sl1G4g6UE\/\/rm07fXQ2NDrNckDWiOu20XxulP5aGsCw2wI2CrnyUwyIATNuBbDVn4Ru790b9d4K4K93\/xaOz30zbuH4\/ZNn\/LfcMEB2HRr1aDRjtNPHdY41QJDlgIzgZSO806iCaW6LSksDGDzkbIuCGJgQxMDGYIBbAWz1J8F\/90azbwWw+DeLcbeD8OAzs3Ziej5GR0eHDfWY8aQRaNbYfr\/N9NEfp1F57M1qQEZg7t5l5NJG8aJ+KmOg5QFMZWZJSwyIATFQHQOlbtFQB6rrsTLtcAdhfKjbwBuGC3bgDYU174Ep1iMLOShW7+SlfKAOON2klDFAUl0aZWcvLlZmVhu02H0BDE3ayK83oE+hPANtCWC0C1N+YqQhBsRA9QzwkrikVo26hRP2TTBQbAfh8RcrW3zd7k2lh45r9bHUOPgBQv+aXS4XcG3qacsSVdbtld2XtS\/Ya+RB9LIGSCFmoK1Xh7uVRJqE2MIaftBX2AwZqFQe6qksBsRA+hngVo2\/wLNAUkbeROuLdj19qWhVXBHu3iDkvA7BBvkk4As+ubpKfCw1DmMRPIFST20R4AA3rp8iB76s0rzvi2vjbsP9x4dO2xMvztnDk7OuKhVpsXcaNerrDVLhZAaMaFsAwy4MgCPSEMhrQbEgxfXv15NPktcyrtqIATGQDgZY4Fv1dluCh2JeD\/ZYfAamWD0LPrs3cwvLNrewtEaNIGaNIChU46MbJ+giLv7uxLSFY1EmqIkVLv+gTIADfv4rL9lDz1+x168rFQBd7mpdgi9+EHNubqVvbsM55SSbXF2rU3Zfir3TSF9v0NrZaFsA01o3NZoYyDEDci2RgVLBRWKDGoX+4ut3cctoFMH4goQ8Ow0TUxdtYmrOHj1+IT7869QIPFw+TKkD1fg4FwdKV16uR\/npM5ei4OmKjHHmomDqC0+eJxsjaffmoall++rTFyyprpZggyCGoPPv377VBns74zNE8eDeD\/r1im3LlrtVVK6+bYbncODUBjDsjOSQb7kkBsRAzhhg8fWDGIIKyshLufpUFDycmF5Yo0KZoIY+wJrKy4Vqdzzohz4n4kDpoj0U3Y6ZfHk+7q230GG9XR1xnh8renNRQHXR\/unnp+wLT54zdomoC\/HFEnVJwQYBFwj78ctb+wp+cV2+XPt1DRos4LAuKNUt9aCUjuoaw0BnY7pJRy\/ullA6rNkwVshRMZAJBlj8QDOMJVhhB+HDb7vaAOVS42AHgcH4UNc6NYKYYoeOa9nxoI0bZObSkp2eXbTvRMHMN56dtUVv8+XUzEK0A7QSULnA5itHZyLZSrDj+vDTuWhXxy\/7eXx05a8cPW\/cfgKlbjMRbLk2pC+88vX22x\/\/LZvZcrVRB5C3C9w+SnqfUSir951G7fIva+O2NIDJ8q7K8ePHzWFhYcEEcaBrIDvXwJe\/f85++c9OxvjZLz5vlJsxf5u7l9d9NpyenY+Chvk18qXlJVtaWrJrNhdi8L1JoLtzOS7vGuleo4+t9PP7E2fjdrT1Ucwf14ZxNnWbzc6vnC\/ptGVjvOFNBTt+9lJ0G2nJnjp9CWmMrQOd8TjY81y0W+OPRTuwrc+Mer\/O5Td3LZvj4lvHZ2O+XR0p9n7pibPrfMTPO185EI+Nno9dw12J+rRpFbpve6\/x7qJy6P\/BD7bdVp+TrAUmldrbWalis\/TqDmoCw9iFQeRS8o3A\/v37be\/evTEOHjxok5OTmQbB2NTUVKZ9SJoD+dX66\/Lxo5MGkuajnKwV8\/XAXz5r\/+1\/vGAzMzOroPx7Dz\/TkOsf30HoK7598btn7Be\/dNw+\/oVn7N7PPm1uzJdfOL5qy1WFOXvdlkXbObiC6\/vn7NypEwm2XWnj++LySTZMTq60OTM9Y2ejQGpLz7INdi\/Fh4t7O5esb\/mizc1dtPPnZ+IFt2NxwbZ1L9hVnXOr9m3rWTDau3FIZ2dn7YbeWbt5cDauC+tf0TsT249Nv\/XwidW+aOvwucdPxTohbzsLp+J+nV5hfiYuv7rnTKJ+2L7WMvOV18\/E6enpRiyDqeujrQFMo4MMgiEAyy4l3wgcOnTIDh8+HOPAgQM2NjaWaYyOjtrw8HCmfUiaA\/nV2uvyu7ODdv9TvTE+9USvUU6al2KyZs9X35YR+9qLfVbo6Y\/R399vYGBgwCam++u+\/vG3mP+nClfbkxevWh3Pjfnk3JZ43HfdtN2QOWwZHIjLd9yY\/Hv52hvG4nr08cHH+LZBoz7kGdmKfsRBV8EKEXq6u6xQKNhAb5cx5o6rN9nP3jVmt167KcKA3bB9ILaZ\/ml763VD9ndvGV4de3TLgLFLsu+Wa+yqq66yix29duxcwb57tmCzyz32ozcP24+96VqD+y3br7SjL\/oE5AE6oc2Uaf9L77nOPnrXtRGui\/tD3kxwLY5eOh7PTTPHaXXf+AXXSetg1mWd7XKA4KXRQUYxXxiH8QB5p0ceGSDv5Enp7t27bc+ePTF27NhhfX19mQYfIr29vZn2IWkO5Ffrrsu\/Pr1sXz+xGC+GLIiA8tefW6j4umr2fPVHv6cvzCzZX704H+PbU\/N2cnZ51eaLy90V2xpeb6X8p9\/PH720Og7cOHxt8lI85o+8bqvd9ZqhVZ3tm3vi8l03XhXXh+NRdvpdXV3m4\/brN5VsM9DbbZ0dnVfQ2WnDm7vjsRl3bOsme8\/rhtb0Sf\/YTN\/Y9AvvGrd77xy1j9wxbG+5tsuc\/9de1WMC4GYBAAAQAElEQVRvvn7A3jjWb6NDvXGfXAOffPS8\/b+PzdijJ+bsxPmlWE6fgH7duPhVDCND\/UX9KtamVvmm09+1wc\/\/E+t5YaJlY9ZqazXt+B2D86R1LeuyznY44AcM5JNQj11JwQgyEPaLDIRylcWAGCjOAAc0OYSapJH0BEqSXitktT7pU862ev2nPWNw2Leaw7\/o84QTbQGHWikjp5wE6tBxB4Y5oEt+fKg7VncHhp1eLIx+JPWNLKoyXtD3R3995VFrZL2Xn2by3y3DU00X55eNQ8NfPTaz5kDwbWN9NCuNiQmzffvMTp4srVdnLYdz3fcZubTOLtW8BQy0NIBxgUoYMFAOgW4L\/NcQYkAMNIEBt0A3oeuKu8QGgqzxKp\/0qXiAGhUJAoDfPCz7dWGeQKOaoIf2tPnUj19nP\/PW7bZrrC9+zwpj3jbebwAdgF61fdPOgaeS3LtlTs0sRgHLgvF1AAPdnfEBYp6w4iAxARVjuXbtTnnsGWAHqb7XCCbSj5YGMC5IST8tslAMiIFSDLD4FaunDhSrb7V8PNppGPeCmJ5CR7SAd5m\/cFdrUyn\/qAMs0vR7aXHZWNjJA7fjQb4eMEa17d9146C5AAU7eMQ66dHmcn0P9RQfmR0eaglkSAFBzPCmLnvtcK8RzKQpeFnZfbkPM1ehl9GtUpHqTGdarSPYSattsksMiAEzt0CHXLAwhrJ2lP1FeDwKYm6\/rt92XdNrb4x2IG4a7TO\/3sr8e+H8ggFfrZz\/b3tFr\/V1mU1MzUW4aBPPX0zN4s2tNXerj+AKUOZ9Lb6PpfJ37uhfV81tpO2bCuvkCAhseMsueXbHSNMAfa9RGmahNhtSEcBwuwjU5oJaiYEsMpB9m\/kr2l\/ECQgoI0+Ld9jj29LbtfKRV02Q9duPnbW\/\/7vHY7znN542yvSJn37\/of\/feXHBLi6Y\/cC1fVHgFCEKnLh9Uk2QwDiNBsEDt9bolzMqE1NRcBXh0eMX7Le\/fRZxImgHXKXvPwEQcvh4\/61b4rf7Li4vG0AOXGADTwBZveB2Tz19sPui7zWqh8H2tl35bW6vDcZuCyCIAW02R8OLATFQIQMsYu6WRCVvoK2w24apYR+LquuQhZMycicrlf7x98+vW9RZ5P0gJsl\/FnoXJNA\/OxOkgJ0O0lpB36DW9q7dyWhXyX2lgJNxRoWvD3BllxJ0casJfPxPT69+mSM8wueq3rGZOMttIg7v8tbf07ML1tXJbbvuuK6a4DFuUOQHwctLn7zbSIuolBWXu1VUrr7sAFJoKgMtDWAITkAxjwhiQCmdYm0lr44BaYuBRjJAYNDI\/hrZF4tsUpBRbowXogX+vj8\/lahGEOMqagkmamnDeH4gUeqV\/Og6MBZwZeaKwOWbz12w07OL9uLMgvEVA9Rzm+fBZ2bJroJzMmHQFX6Zox+g8RTS91+aszt3brKbr+mzbQNdtrC0HB\/iJdhhPlY7rzHDzol7Wsil1QYy6INSJlAPSumorn0MtDSAITgB5QKUSnTaR5lGFgNiIIsMsHD7drOoA19WTZ4Ap1hAEY7l90sd8GWV5JMCCQILbCjWnjp2TYALeOgn1OfWFkGMu83jeCH1d5L8dklf5sitJA7vspOD7vVXddvK2aO+hp7\/IagAjEF69jMfsmp3YwiC\/O8w6r71vbb4unebLyOv7zWC5XSipQGMo+DYsWPmghiCFSdXKgbEgBhoBQNJC3s47ujmrlC0WqaO8yMEEKvCKEOZvqNsQw85lwokGJPxQhCohHVfePK8\/buvv2QEFtzmcW0KHSs5DjsTXIEVSemfBCzFNPw6t0ODH8X0K5UTeJx7YO1TQxcevT9u7nZj4kKZH\/1vvse2vO8Tq+D7jeZ\/6GPxdx358sF3fqRMT6puFwNtCWBwlsDFBTGUQ1AfylQWA2JADNTLQNLCzkLvAg+\/fw6k+mWXZ1eh2M4EfaHHU0i7r7kcGUQCgoJG3UKJurO5haUIy2QtDAwoJ9m3tLxs3D6i0Wuu7jEebd42UIhv8\/Co89zCsvlnVLAZ3SQQxLnAxNW7MreiXN7V0Rdw5VrTYk8N0R+7Mbl\/hwuOCjEDbQtgGF1BCiwIYkAMtIqBYgs747vAg7zD+2\/bYn4Qw6JNGTidpJRxkO8e67R\/+UPDxgFnUOv5j3DhZ\/dnwns8m6CM8UqBNo+\/MBefe3locuWcy\/hQlxU6VoIsfHvXjZsttJGgK6nfW8f7LamOPt2tKL+dHxj58mry7L4Ue2rI9aODt46J\/KdtDWDyT688FAOtZYCFE7R21PSOBhegUguTdAliPvf3d9i\/evc1MSiHAYXfP3UglPnlWvIuWDg1sxC\/4db1QbBA8OXvIIXjn7r8Vlza8C4WghZ3ToXdpF3X9NkH3rTFwuAFfWRubDOzwR4zdpZ4D0xYx7gEd4C2ABnt0aVcFXbtMjtyxGxkJG5WaXDCmZi4gX7kmgEFMLmeXjm3kRhgAeOwJnAHNjeS\/6GvSXywmIZ6ruzqkoIYHpv+Z5+fWvMuGBZl19al3IJ55dZohXeCyyl9gsvFmhICAN4e\/PSZ+bg9t2nY7Rgf6o7LBDFx5vIPZx82PX3mUvxOFt7LsnNbT\/wmYtQIYvA7aeeFegfGdk9y\/eO3bDN2lpLq3C6Tr+9kTr\/WlNtDoJL2nIlht6YSXelklwEFMNmdO1kuBlYZ4BZCuIBRZhFfVcpDpkIfSvHhFvawKwIMgj9AAMj7UJAVexcMi7\/fF7scL80uGGPT\/qtPX4iHYA7oEyCnHFfU8IPx3I6J+04jvxvsdWWCCPQp84TRyxcWjXezYDcy189P\/cDWNTsv9AHQIQXkAcEOaRKS6pJkSW0rkRGQ8FSQQ7k2le7WlOtH9ellQAFMeudGlomBihhggUk6sEljghjSjYRyfPgLO7ywyALyDpwX+bWvvWT\/6I9O2Ee\/MLX6nhRXT8q7YOiLnQkChas3FaKdjZXdEOr\/LApgPvPEkrlABhlgTr5y9DzZquHsDA\/I0hF1gLwD9r3vlqusr7tj9aAudQQx+Dg62GV+G+wi0AI\/\/fvH7Z987nkjX2\/gxZj1wn9qaODN95Ttjt0aEComyUIdlbPBgAKYbMyTrEwHA5m0ggU9k4aXMBqfQAmVolW0Y2En8OD2BjsQyLjVAthJYYGnA17yRurek0LeB++CoS1BiS8nf2nR7E+eXSK7Dkn665SKCAiWkqqSDsliG8Etj02HbfDRb8POkbPLcYAOgQ5tqSPAId8MYKuPUmOEuzFuVyZMw3e4ELxU+76YUnaorr0MKIBpL\/8aXQzUzYD\/F3TYGXUglGe5zCLKrgBI2hko5S91wPnv8izSE1MX7dvPX7BHjs+u7rjwCvzllSeV4zfJunakPLUDyJfCfHIMs+7R51J9+HUEX34Qgw+UOR9DAOB0yc8trhjPOZnxoS5XZe78DG0QokugQ54gjjMz5AFBDCkgiCGtBYwBwrbIuF3HfLLjs\/8zk\/HOD3P78OcfNtu3z+zkyTXN\/N0Y\/50tYd5\/hwtBj3tPjEvXdKpC5hhQAJOlKZOtYqAIAyxgSVX+X9hJ9VmT+bsEznYWVYIaVyatho+nzlxa81QP7d2OCws970tBBjgESwruevVmEiOAiDPBj56CWXenxQiq4jbF2oW6SWWCGLeDxC4SOgQAgIX\/Pz18Or71w0vr+JJGArTxoStvxeX8zE2jfbEdVsE\/ghqn9uzLCzZ9yZXKp36A4uxz80X6z7\/4gnG77i+enrHvnVrpmKAJmx+ZnLVTMwvlB6lAg90XgCqp3hcDE9lGZ7bNX289L8cDYQ0yUKk81FNZDKSZARY0f9FmcaSMPM12V2MbC6HbJQjbEcQgQwfgN\/4jA8X4QJc+xy\/vTvB4MfqAIIZHlF9zda+9enuPFTosQoex68JjwjxOjR7wx6LssHusw2XXpH5giQ1gjUKFBfwKg7pTM4uGTwQAdINvLiCg7M7P+DbQD3XA1ZMHPZHjTkbfv\/nYtP3nxxftX375RSMAQacYqHcBiguk0GW+\/p+HThtvBma3h8Dw3NxSvMvFgWN0sJn0pdnoXhyZGkGwsrL7ct+aHnTIdw0dmSxUE8Ck3kECFF6OB8g7g8kjA+TLyV29UjGQJQZYtP2\/yilnyf4kW1nYQVJdKGPR5i98wC4E9ZXyMR7tToxfDmJ4xX5nFHeQbh\/oohsjiPmld11jv\/ET18Xwgxfs41aMH8QQELzt+h77wE0F430pcSfRD+ToublhgcdegM2UI7WK\/jMuZ3Dw2zVgp4SAgLILAMYv+0aZeup8GyjT11tuGCAbY\/wyFxQ4nExK8HJpce39MAKRYjYTWLkAhfYAGwissOOzfzWNaB0IHJ3Q3QKbv3wrzMkrTQleOPPCVw8snplc10zvi1lHSaYEuQpgMsW8jBUDTWKARZKuWZQA+SyChZGFHbC4syAW84O\/3sN6t7g6PpLa+nXj0ULPo8V7XjFgvNhtW3\/B2HlAxy347L6Y98+3kfHQ45YO+IHrN8W3WghWkgIp7KWN151Rpk9flpRHB174tmzequu+HiDUJVBAhm\/jUVDiAhB\/HNcX30JNcAHGIy5uGu218ajNeJSnD9qSX3aHghBGoK8oWfOf624lsFo5g+NXEsT4ZfKFy28DJg\/YkeH2HegudBhAXg1Wdl1+JW7Ce2HiTPADOXqBuAlFddkMBnIVwLDD0gyS1KcYyBoDblFikWPxp9xqH1jEQC3jFlvck\/pikT43l3ybIWlxDfsg6PBlBC0s1D\/z1u0lvwKgmI2x\/Oh5+9UHz6y51UIg5MaBl5UF3kmupOVsjvs\/NhM3eGl2If5qgO9MXbSvRjLKcUX0g8UfX6KssXvy0syiDfYWKMZgHG7jkMaC6Ad+A3aUfvk9Y\/apH79ulQPkkUrif\/xJqujtKr7E9EaBCfbxKDcBCzte9BGJ41t13L6jPNRbvA\/qi4HdF1Cs3sl1K8kxkb20tisjxX5yiwgomEnxJMm0pjLgL3BuIBapVgYxjEXwBKoNoFgMiy3u+OMHHAQF7JjUsrjSF2CHJOyTMnL6RydEKRt\/d2I63knx21TLP\/377V0eueOGoITdDLfwc+uFMsEAcAEAAR63lVzZ9YW82G0criGnBwfAlcOUOuDL\/fJ4tIvj17nA5e2v2mTs9rxwbiF+wR72ozfUx\/t0uoxDxuDqTSu38airFOyqcNuoEn2CHFCJrnTSxUDuAhgCF0AQ00iqjx8\/bg4LCwsmiIM0XgOnZ+ft9yfO2tLS0jp8+fvnWnLdfuv4rDGWbwPlLz1xtqLxl5bX2+73tWuk2\/7FO7bbz+zZEmPfawfW+er0N3ct2+bu5bLj3nFDn\/3jt26zA29a6ZNyqfktZuPcwpI9dXouWpAXY5u43QKwBw5cn9iELAmlbHbjunGWbdkGejpsoLsj\/rhjJ4ogZzCSPffyvIHuzmW7ZnMhhj+eRW2x7eL8iq1+HflT5+bW8HbnK1d4pg31DruG9gGtywAAEABJREFUu9boOR+d\/srYnUY7cMNVnXbHK3rtjhsGbG5h2RaXIh8i+8cHC\/aGkR67921b7V+9czie27dHY9JmYX4+cQw3VpjOPnq\/JZ15WR68xrpvfe86zDzxZ1X1H46X9nJ8ceTwR64CmEYHLf5879+\/3\/bu3Rvj4MGDNjk5mWkQjE1NTWXah6Q5kF\/HbWZmpigeP9rc65b+f+vhE8H4K\/Z87vFT6663pPl6+YXiPhTmZ+zcqRNxPy7lOrh5cDZxzFf0zsS66BQDNh\/+xjP28S88Y\/\/mq5N272eftt97+JmS7YrZeP78jHUsLdj8xRV7ZmdXUjcnjOXsCG0+Mz1jILSZNoB2blzGiRfN+QVbiNDTsWQEPqRDUcC2rXvBdg4uWt\/yRWOcqwpz6\/i5dGGtrc5GUp9nxgU7C6fivqi\/cOGCFRZm4\/Kre86scoWdINS\/qnDJ\/sbIov3kjUv2wTcu2IidsV\/50+ds6uWLtrS4YJciHzYXFmxr1yX7XHSduLk9ceKEMRYpfVaC43\/1sJ1\/4D7\/43s133Fuys6\/8Sft3Fs\/vAZnX39P\/AdqXj8Tp6eTD0yvEpPRTK4CmGbOwaFDh+zw4cMxDhw4YGNjY5nG6OioDQ8PZ9qHpDnY6H699oYxGxgYSMT4tkGjPom3RslGRkbisfv7+82Hs6lvy8iaa67YfL3rpu1xP66dS++4Mfma\/bE3XWs\/evPwaht8pYy8lG\/fnR20f\/+dgv3XJzvtu2cLdnahO7Z7YrrfnpzbssbWsJ8kG7cMDtjYlr7YDvzv6+uL+8N+bPL5xzZspI5xj8922cWOXmNs7GI80vuf6jXwqSd6jTLjMk5XV5c5dHQWbKmj03q6o90Q67TJmYIdO7eCLx7vMtowTogffu1Vsa2hPOSZeQPY\/H\/eNWL\/62399k\/fMWaUsRNgG3YCZyv1v\/Se6+yjd10b4Tq75\/ZrY07PdFxlpy9dsR+7Kb+82BPb03f5Otm+fbv19vYa1xVjVIL+r\/7rkksB9Un9FLsWk3SzJMMv5rckKRmtzFUA424dsRND3s0JeWSAfDm5q\/fT3bt32549e2Ls2LHD+GDKMvhw5YMhyz4k2Z7kV5Je1mTV+HXXa4asUCisw+3Xb2r6dTu2dVM8rltYXYo92zf3GPU+98X8+pHXbTXfD9pSvuvGq4r6QN0vvGvc7r1z1O59+6hR9scK8399etn+9NkFm5xeso6OjhgvzCzbydnl2IevTV4qOhZ9YePt12+2heXOWN\/Z+Pdu2xrLljq6Yjm+gyT+sfHuN261kcFeu2W83669qidu8\/UTi\/af\/3LWSGnrQLmnuzvm5tqrumOb+7o6bXSw2zb1FIzHjpeWV3zp6FhJ8Wm5sytu4\/pxtn7ojpFEOX5dXO6O\/f\/6cwv2yUfPx\/jFP3\/ZHn7BbPumlTp4AHCJba5\/Usq0pX5kqD\/uizz9\/skz87HtHR0da9Kp80uGbf51Ql99UUBM23LofO4xW3rmESv1j3r0wr6KXYuhXtbK+MXvYSlOslrXmVXDi9lNgALCemSgUnmop7IYyAoDHD7lEKqzlwOVlJE7WTNTxkrq339xWlJ9KMPepMePQ72wjL+hLCxzTsQdhg3rOAjrZOi5fJhyUJnDrjxJw1kO\/MNm9F6aXbDvvDBn3zm1bKcvLBmcuDrqHegfO+jDyUjpr9gBWw4E09enfvw640kp3qr7ym09NDNe07KpZ+3HOodmeUSaNkl8hnI64vA1+Id\/+Jx9+rGziFbBl1Q+9PzSatn5sCrwMtjqFddkw8O9rvKmkV6XNdu1y+zIEYu2YK7ISuQ4vBt+H1JSOfyOpBJdqirFDKy90lNsaHZNk+VioPUMhIsS5VZZwVgs2G48AgrKyJ2smpT21ehXostOBUFCGDi4ttQxLnAyPyVw8Rdn+qHsHkseH+q228Z67MatHbatv\/aPWezwx3V5ggby77px0FxQQjATBi\/ouKePXJtiPiH3\/XrmzCX75nMXzD2izRND9Meh2oemlslWBDeuU2Yc8nA07j2hRKDFu2fwifpaUMt3JNUyjtqkg4Haf7PSYb+sEAMbhgG+fyZcDMo57xaLcnqNridYcQvrh992tVFu1BhwAGrtj50TviOIL2\/k9fZdnR1rumIhJSBhR2VNRVRg3BfOL9hn\/vJlC4OLuYUlC3dNegpRo+g\/wU2UrPtfbH4YHztoMLewNlhwbbCFeoCMhT8MCCiPR8EU9QBdH\/QBkJGyG0SeR7SnIj\/JAx5xZmfKBTHIpi+t2JXUL\/WAOkDeBwEtZWzj5YG8OPDG4V576w2bEAtiYIWBMj8VwJQhSNViIA0M\/MWzc\/FL0f7vB09bte9Vaaf9SYtXPfYQfHBrA9TCg7\/DMH75r\/+FpWVzQYx7fwoLbBh0ubH\/2Rem7E+OnrdvPDtrBED+oo5vBBzg0uLKAo8MECCQhmAsJ6MdoMzOCUEW8MehH\/wHIQfvv3WLuYCAW0vjUfBCX0nBmPPH9fONyVlU48CM98YUOjqMl+4CKuCGIIb8UHTHaqjnSuDn+0C9Q9K41MGt34Y3KXPbjfkJfUJfEANJDCiASWJFMjGQIgb4UA\/\/gqfMApQiM5tuSr08sPC7HQaM5XuOtg+sbJEQxOzY2mMs+Mj5Dh+fXzc2OxO8eI327ErwxYMs6gQxvV0rH6cnZxaMoOM7Jy\/FZ2BOnFswAjlAuxBuMacP2j354px9+8RFI\/4ZH+paVedNuui4AMdV+NeC64sdHOoZk0ABOWUH548rk3JOhv7JA\/wjaHG32y7OrwRkBGav33YleEGX\/hmHPCg2LnUOtGGXjnZ839L45WCLet8nym2Chk05Ayu\/cSk3UuaJgY3KgFt0OXcQcsCHfCjLa9nxkORfLTywUBMsvDS7GHfZ19Vhg72dVojWZeTg0J+dsv\/08GlzYxM4sDNBg4HulY9OFnnKLoghEOLMyItREDN7+RbL89MLcb\/oFQMLPgs4t1LIP39uPj578r1Tl6Kgqiv+bqYtUbD1l89fjIMjf0eGPn0OXGDArTtAGR0H548rhynBz8XodhjBWVd0e60rcrUQAV83Rxz90Cv7bPdYJAgaMg4BCWMCyoHKuiK2+Lb7CrF8YsJs3z6zkyf9KuXFQMzA+qswFuuHGBADWWCABSALdjbTRgKLp85cKjsEgQFK7KIQcJAHvAmWgObo6Uvm5Ow8AHZsWEgZY8ndS4kacVjWBTHz0S0oFvwL0Q5FV7TgOzkLPgHNeLSL4gKlqOm6\/8wh41DBm3SxhbxFP+gDm1Zsm48kZthLBrmvSz\/ISYHzF1mlGI92QdiJ4mkm2hDQDfUWbGyw27ZFAdRQFMCUC0xqGZexknD24mKSWDIxEDOgACamQT\/EQDoZKLUYUAfSaXljrSrmJws4t1x+49EziWeDWMiBs+YtNwyY20VxMtLuaKXmqRvy7DycjnZmADsp\/+WxM\/Gux+MvzBll6tEjiBnkkeXozsrspSU7Nbtg56O0r7vDhjd12bb+Qny2Zmxw5TaQbwftQxAkPX1mJUjxd9zmo3tJ2Fbo6LAoPrICP2zlH0EMOfgB3PbiTAsodpYEPdo4zEW7LYAyde99w5DduXOT3XxNXxS0dBl+9hY67PqruqPdoG47c6FxQQXjMW4SqNvSV0iqkkwMxAwogIlp0A8xkF4GOCOQZF2xA5JJujXIUtck5MHtpHDY1RnLbgmLOGVSFnLgFvM91w9Ei\/BKQIFODwvzlm4bIBAxM4ITdj2ibPw\/2lyxZ8\/OG7sxCNhdoR49dl2i2MI6o09Rzr9wRoTF\/eT5hTjQuXj56aFL0XofL8ZRQEMfIahzMvo9HQUI9Et7dn3on3psYIeEvI+5aByuhaRzLT4ffhvHJQHgxNRcFKDNxQeSOUzr9AhYwgPB2Lq1iB+uXbWpsyVsh0+hTGUx4DMQ\/er5ReXFgBhIGwNs2fPFeM4uFhE+9JE72UZI8Re\/8ZVF+\/np+TgYCRd1Fu1iizly9N3C\/MaxvqiP7nh3gX4JTrhT5EAAEcU4Voh2P8ajW0HsRrgghtss7LKw0BeiT1LadkVptKFBV0aZfE+0iVBuMcYvggfaMDbj0RcBFIFRf3dnbCNnZLAjHiD6Mbq5y95142a7bbzf3G2oSLzmP3ysEUQFuByPbhe5HRx2WCKxPfTsrP2Tzz0f3Uqbj4GMMzGkoJwf6FQLbMF\/126jXt\/Of6WVMxD9ulWuLE0x0DIGNNAaBu7c0W8\/c1vB\/vFbtlmlByTXdJDyArdXQDkzWew4KPoP92wz\/zFhvx3BDe9p8WUuz2LuFkt\/YR6PFvO7Xr3ZOLPCUzc8aUOeduyukG4f6DICnz2vGLAffNVme9O1\/bENyAlm0OmKbu90RZ+qBCGUATYD8sVAAHIp6qQQtXfjozvUW7C+6JbUj988FAdayLAVOwhmPvCmLRW9YyfkljK7L66fsch\/+gYENYyxkl+5pdXsoAJ+mFeubUCZ8QUxUIqB6FetVLXqxIAYSBMDLCS12MOCBcq1RQck6SEHSXX1yB56fsl4v41\/q6dcf6\/c2lNUhcAE+AoENQAZwYILYijDKeV73niVETD0FjqM9jyZRD1wsjjf1WGjg13xU0v0yS6N25mJ66P27MrcNNxjt450RLsjfYjXAB6BL+wpdBo7OtyiYfxCtOvDjsymaPflf3nT1qif\/vgdLbTBZnZe3EJPGXkSqAPUMSYg7+Pp4BA0fhHEAAIK4Mby2zU67+xsdL\/qL58MdObTrbq9UgdiIDcMJJ0FSXKulF6puqS+KpV958UFC19Lzy4J45Xrg6AjSSeUs9MwMbXy+PHE8xeN20gsxv5f\/AQ13IJ5zdU9xpkaDo9e1V+IgpRCfCsImT8Wt1J4hwz9criXcy\/LkQJP6rx+tC\/embl+S7cNRXHWkPfCt0jF8I1gDbizOchdELG5p9O4TYUMYP\/vTrwc201gQ3DB+PhAvUPot5OjS94fl7HpF3mInkJHHMCFcpXFQNoY6EybQbJHDIiBxjHAYk1A4PdImcXMl5XSK1Xn91Ftnp0AgoakdtiYJPdlLOD+os1f75R9uTvo69oRiNC38582rs6lnDnhiSJupZyfW7LuaEHnUC316DMGKY9Gjw91xQd\/L0UKp2YWjHM5T8WPY6\/cerl2c0f8HhnagqJcHpuJbhF1oWIXF5bioCnagInL\/Pi977y85kyK7wP1wPebMjZiK\/KkcdEhiCEoIu\/AS+Vcnj6AKysVA+UZaJ2GApjWca2RxEBLGag0QCilxxtpOU\/CX\/2h8SyioayRZewq1x+Ls7+TQpk2pOyquF0NdhXYMQHUh7azSJ+aWYyChAWL7uTEjz\/3FizOsyPCLSH641YKqQu86DeKb4yUQGDZOoyghxfQERz89enl+PYYOy1fePJc0YO2BBjjQ92GfRzmxUb6dbexClE0Q0CF3CH0ATl+h3zAo7MXHQfGu5Lvst5CRxxE+XK3e+P0lIqBNDGgACZNs+I2IUcAABAASURBVCFbxEALGWBhKzccr8X\/9vMXjFsl4dtfaVtJH+glgaAhSY6MOkC+EiTpsvvgDqmyq8COycTUXPy4MMGFbzv5S4tL8ePSLoDo6OiIh3bBG0FGLLj8A\/nRly7ZuUtLhmpXZ0cU+JgtR\/X0MfHCJTs5SykSRP+\/cnQmCpBWdmai4rr\/BEYED\/E7ZAYKtm2gK3682x0ipgFjkjpgt8v7aRIffr3LMx5B2S+\/Z8z4NmvK1NEe\/giIKGcJsnXjMKAAZuPMtTzdYAywCBVzmTpAvUvJ+2BH4uzsYvwIsZOzC8DiT5l2gHytYJFMatuIv\/ydbQQT2O2Pw\/cKhQEJi\/fIppXbOOhG8Uh8FoUDui5wIGBw\/aLjI4p\/DHREQt7OS+gyNWP2\/LnFSGLxuZLQjrgi+kGff\/cNQ\/Ej0VFx9T87P4yPgB0SdnnIA9oA8qVQSoc6B4KVcPemVL8tqdu1y+zIEbORkZYMp0GyxYACmGzNl6wVA1UxUGmAEOqxYHP7hTMj40NXFnUGd4twI4KMt72i13Zfw5Jvq0\/YYAuLKWOFIIAAoTwsowOKvXmX7\/T53BPn7IXzC4Yeizh9vHJbz8pbdKMdEB6PJnhwgQM6AD1sJJgoEOVEAh6bJmgpdEaF6D8eRXdk4jfnnjh3ZdcFLuE2Ulnz33GJ3z9y4+bVOrhmZwcBc0Hq4Nq4cqkUe5Pqk\/pwPibpSyYG0sSAApg0zYZsEQMNZoAF0V+8WJwoI\/eHoozcyVicWWzHh7ptBVeCGBZ0AgPaOP16Ur4Y8M4d\/atdcLbjK0fPr5ZdBhlPzwDOlFB2dX6KHB3wlei2jV+H7ZSfPTtvf\/z98\/ae33ja\/vann7Gf\/v3j8W4LdeNRwFbgnhCFCC5w8Bd7fIcvdHliCPWu6NO0KwpoyBeivDu\/EnWxGpzdNNq3ZpclnA92hbjVxc4L7UAhioZeN9wbzwPlsA2ycnD2Or1a+nBtlYqBtDAQ\/ZqlxZTG2LFz504DYW\/IQKXyUE9lMZAFBpJsZPGq5NaAr4f+eBS8uP7Iu\/Mkd+zcFC3Cg66q7pSDrl99+kJ8i8V1FgYxLOzIXD0p5a8EgU6oRyCG7ngUlPDiN17YxlM+3Faaj+7sXFpcjr\/b55vPXbBvRSAYGY\/8Ho\/0CXZICToIVuCHvhwof+rHr7OPvmPYbhnrM4IXgg3e48IXItIXuu6AL3mCINrBL2dPAGXq2Alyh23HIxsc37ywjx2jpDa080EfwJe5PONU0ofTVyoG0s5AZ9oNrMY+ApRjx44ZIO\/akkcGyJeTu3qlYiBPDPBXdyX+OD0W7VCfgIBFOJTXWp6+tGxfemYpsTkBChUsyG5hp+zD6SArpjceBSPcikHn6Ok5m764ZAQuy\/FxW6RmC5EJT525ZN9\/ac5Y5DnU+ocfuMFI\/SBjRXvtz3fdOGgEMh9\/56jduXOz8abeOFgaXNm14skiOIVPggjXGpnLF0vh29XhX6k2BHPsOoFSO1Sl+nBjKRUDWWAgVwFMFgjPt43yLk8MsNiy6DqfWPgoI3eyZqcs2kljcI4EUFdMhzowHu1mjEdBDEELZUDw0sm9HgqXsby8bJMvz685E4PPl6vLJgQy7\/LOr7z26i77Bzd32r\/+kZGKvv6hmrFCY8KdJ+oJ7ghqyGcWExNm+\/aZnTyZWRdkePMYyFUAww5L86hSz2JgYzBAQADwlmCFHQl2IQBl5I2C\/5ZaAhLg+mZBd3AyUp6CmgjerIscXdIkcBvoE39rzG4d6zfOtITBS4eZFTo7bKCrvo9E+HF88b1VnO8pZVc07Jr\/BIhrBFEBf0GxnRXmqpIdqqgr\/RcDuWKgvt\/WlFEhc8SAGKiPAf5iZ6EE\/m2Iahbhai3gKSRu8bigxL1vxr9V5RZ2Hu1G141BMOLvNDg9V+9S1xc7JByQDeOUQvRJ2BcJX3V1jzXC11r7IADyfeCsDj6MR7tIpMD3l3I5EOCU01G9GMgiA9GvbRbNLm0z51wavRtz\/Phxc1hYWDBBHOTtGvjW8Vn78vfP2dLS0ioof+mJsw253k\/PzhsIedvcHd3QWV4ybuGA7s7laPzlNWPecUOf3XJNrz11ei7WQ+eazQUD2Iud9IveHa\/ojdovxdjctWyUkVN\/y1ivvTu6zfPq7T0WxSvRB8my9USfgtv7O+1V27rsR17Vv2Zc2rQa2Pov3rHdDrxpi23qtlUf8dPB+Ytt8OfkYYr\/1KOXRXA9gIX5+bbPSxb5czZHF3q5\/5msj351M2l3UaObEbww2P79+23v3r0xDh48aJOTk5kGwdjU1FSmfUiag2b49fjRSQNJ47VK1gy\/fNvx77cePmEzMzPr8LnHT9V9nfzew8\/Yx7+wgns\/+7RRZvzvPn3CPvvdGeu3Ods5uLiKqwpzFo776p4z9rota3V8e\/GBPtH7BzdetJ\/YAS4YZeSMiQ1\/8b1Tdl3\/vL1lrMP2Xttpe6L0rWPL9s5r51d10a8X9c7ZuVPJ8+F8dv5i582Ds+vmDb1X9M7UPXf076Nev\/y+yuVPnDhhFy5cMNJyuvXWt9Kvem2tpj1+TU9Ps4zlDrkKYJoVvDDrhw4dssOHD8c4cOCAjY2NZRqjo6M2PDycaR+S5qDRfn13dtDuf6o3xqee6DXKSeM2W9Zov0J7R0ZGbGBgwPr7+9cAGejbMlLztTK1vMUmpvvX9E\/5ybktNhJdg9NLfXbsXFeEQoyzC92xbjjua28Yi+VbBq\/YiQ4Y3zZo1Pt++WVng\/OPNvTzt3dtt\/\/jR661j951nf3Ym641\/AR+P7XmmbPeq4bjPmvpA\/uxE\/h2Uw79xfYfvXk45sfVU0Ze6dj4Dcrp41fDPzuKfJ5u377dent7jeuznF311rfSr3ptraY9fnFNWA7\/5SqAYX4IYhwoA24nORl5ZIB8kpy6ELt377Y9e\/bE2LFjh\/X19WUafCDywZB1P0L7G+kX7yf5+olFKxQKq6D89ecWWj73jfQr5Izy2NZNsY9dXV3mA9+3b+4x6tGrFheXu+3zRy\/FfdOX65v81yYv2clL3fbSXKd1dHSs4oWZZXthZsmSxr3rNUNxX34\/9HX79ZuKzolvQ9gOG0aG+uO2zOsnHz1v4Bf\/\/GWjXK2\/vv43X+y0\/\/r9LvsP35q1Wvurxt+7brzKfuFd43bvnaN279tHjbJvT6k8vuI3KGdrs6\/F0E7mty8KrEN5o8ut9qvR9hfrD7+47sM1LQ\/lzjw44XwgIPHh5KROTt5HMbmvo\/zGY4CDjxvtyQ7\/8Kg\/4+4ArC+rN8\/TRhfml4xvuh4ZWN8bB3WTxg0PuXJYFruRr++lMsnZC4vW6MeQG9UffuGf86QSf9Fx+pWkjbK1krGkIwYayUCuAphGEqO+xEApBghwStVnsa6WxbKcn0mLKY8E88TR4y\/M2eMnL8VdjF1+6RsF9wbc28avfL0AcgfsdI8qV\/Jod5INri9X18hglWuj2v5oA5xdflqtv37bcnnGrNbWcn2qXgy0igEFMK1iWuNkigG3sCUZTR1IqqtJVqYRiwxvrC2j1pDqZiyW\/g6C\/xj0+FBXbPPJWYtvH\/mvzue9LeU4Lldv3j\/fBk9sSbs8fj15+CdtFML+ij26Ho5Xjb9h21rLoa219qN2YqAZDCiAaQar6jMXDNSz6DWKALe4\/eqDZ+zXHls0vjOoUX2X6qeRiyVBEVxy2+jpM5fM7bCMD3Xb+OUghl0Z7HGvzq8ksEC\/ErAIs5uDDU4f\/yhjG3knD1PqQChPKjMOKKVPHXDt2337xrfF2eRS6oArKxUDaWNAAUzaZqT19mjEIgywuLHIuWo+zCkjd7JmpomL29HzRlDTzHGb0TecffTtw8Z3BPHlhONR8MI4vMfFnYEhwGk0x3DFS\/kAL4Bj\/rjtBLAJGwBy0hCVBlL+OLwAcKA7+aPV749gJw23b+r1PeSsoeVdu8yOHDEbGWlot+osHwwk\/5blwzd5IQbqZoBFrprzFnUPeLmDcHHjZV6Xq4yF2OWzlBKcuB0W3+6RgQ6769WbjAAnDCx8vWJ5uAJhfWIAeGwmPrAb6jLP4UIe79q8anOouq6cNM7s\/JL1di6v6uI7\/TPOqrBMJsmnMk1qqsYmbHONa7HVtVUqBlrJQPsDmFZ6q7HEQI0M8KFeY9OmNGvV4tZo4\/2F0u\/71vF+q4XjcOeDMv3CT7W7GyzkBKs3jfQau0EEJuymuD7pN0SpceaWOuxnbisY34mUFJiV8pc6EI7XrLLzHTsB5WaNpX7FQKMYUADTKCbVjxhoIAOlFi\/qQAOHa1lXLIx+EDPYY8Z3Id25I\/mJo1KGEWCEu1GUSwUcrj8CD5f309+deNk+\/a2zxlNS7juZKu3T78flpy9ZycDM58K1IfVvNVFuFbJ6XbWKn7SNs9HtUQCz0a8A+Z9aBtK2uDWKKIIYdjr4S5\/did1j1X8MEYCU2mEptRBTB0J\/Hpqctd949MwaMe+j4YAxQcyaisuFpH4uVxnB2VAUoLlymOJDfJtq56bVKvpj3uFoVaiMGBADiQxU\/8mR2I2EYkAMNJoBFjEWM\/rt6OgwFsNYVsG5DNqkHSzWzbKR4MBxF46RtLuB\/h98J\/n7Yghi6AMd0hDFxrlltCdUXS2zS8TBYkBwRB8EdIA5XlVMdaYFxk1MmO3bZ3byZAsG0xBZY0ABTNZmTPZuKAZYzNit+N93X2UH3lCwWm61tJMwFn3QaBtKBT\/UAbgjMHBjx7JotwO5k\/lp0gFjV++eKkryhf6qGafYrS\/kbjylYkAMlGdAAUx5jqQhBtrOwNb+QtttqNYAf5eh3GHYavtG3w8aKDv4OywEFwSA7GwAyk7PTwluKI9ffi8NeQfeW8NTReyWgCRf6LeScQiASt36cmMqFQNioDwDCmDKcyQNMSAGqmSA3QRujfjNKBPU+LJ68gQNfhBDEEIZedgvdaEsLNN2fKh79eV61BO8vOrq9beCivlSyTj0WwwEOMXqJBcDYmAtAwpg1vKhkhiokAGpFWOARbhVuwwEK5XsfBSz1ZfTlwti4hfuXdNnH\/iBreZuH\/m65AliSKtBqQCHOlBNf9IVAxuZAQUwG3n25bsYaAMDBDiNHjZc+BkDVDuOC2Jox5mYbzw7azyFRDkJNY2x88pTR36f\/q0vX668GBADyQwogEnmJfVSGSgG0spAGEz4dlIHfFmj89ym4qwKSDqvUmo8d+uL4AU9Up5CSgpi8AOgVw38IIl29MHOD3LKghgQA5UxoACmMp6kJQbEQBUMsCAnqTd7l8EFIP7Y3OohqPFlSXl2U5JufY0PdUW7MAvrmtTjC8FKo259rTNMAjGwQRioMYDZIOzITTEgBmpigAXaD2LCXQaCBVBT50Ua0V9SAII6QQypA7rAlUul45cP9vL1AuiFviCrFfRVa1u1EwMbnYFcBjA7d+5cN6\/IQFiBDIRylcWAGKiPAYKYpF0GdkO4vQM+\/qen7aHnl+obqMLWLmDxx\/fUAAzRAAAMm0lEQVRvMZUKJm4a7bP\/693XGI9iA3yrcFipiYG1DKjUMAZyF8AkBSPIjh07ZoC8Y488MkDeyZWKATHQOAb8wCDpFs9DU8v21acv1D2gP07YGXUgaXx2ZwhqaOPvGlF2cLeL6MPJlIoBMdBeBnIXwBCMtJdSjS4GxEASA+yAFL3Fc\/R8UpOqZaUCkJLjH5uJx2Jnxe+DgIUy8lgh+z+y5cGuXWZHjpiNjGTLblnbEgZyF8C0hDUNIgbEQMMZIMCot1MCDQIO1081AYgbnz6Sbn25PpWKATGQDgYUwKRjHmSFGMg9AwQTVsRLviqhVH2RZoniYgFIqf6pA36HYdmvU14MiIH2M6AApsI5OH78uDksLCyYIA50DVR\/Ddz5ygFbWlpag+XlZbt5pLvhv1Obu5fX9Zk0PvbsGu5ap6v5rX5+xVk6OatwmcucmgKYCqds\/\/79tnfv3hgHDx60ycnJTINgbGpqKtM+JM1BGb8y629e\/NpZOGU3D87azMxMjI65c\/bqnjOGPGk+Gy1jHH\/8wvxMbA82NHqsvMxZyIv8ytZnP\/M1PT1d4UqXLTUFMBXO16FDh+zw4cMxDhw4YGNjY5nG6OioDQ8PZ9qHpDmQX+m\/Ln\/sTdfaL73nOvvoXdfavW+\/xu56zVBLr0N\/\/I\/edZ1RTrqW6pXpWmzAtXjqlL3iH\/0jG+vsbPo1kuf5GhgYqHCly5ZaZ7bMrc1ankziMWlA3vVCHhkg7+RJ6e7du23Pnj0xduzYYX19fdUjRW36+\/utt7c30z4kzYH8ys51OTLUb\/OFPpvraM91yPhJ11CjZLoWG3MtFgoF64s+rxo1L8X6yfN8dXV1JS1rmZflMoBJCkaQgXDGkIFQrrIY2OgM8FQOaBYPvHvlVx88Y\/\/58UX7l19+0Sg3ayz1KwbEQLYZSLI+lwFMkqOSiQExUDkDBBO8KRf4b6utvIfSmuVeKFe6tWrFgBgQA2YKYHQViAExsIaBZgcX7Oq4F9rxBJI\/OG\/F9cvKi4F0MCAr0siAApg0zopsEgNtYsAPLkITWhVcYEM4tspiQAyIgZABBTAhIyqLATFQlIFGBBfFXhDnf9tzUQM2aIXcFgNiYD0DCmDWcyKJGNiwDBQLLiCEOkC+Xviv+6evE+cWbGLqop2YnrdmnLlhDEEMiIF8MaAAJl\/zKW\/EQN0MhMGF2UqXt431rWQa8JPX\/TNOR0eHnb1odnp20caHuiJ0x71zu4qDxHFBP8SAGBADCQwogEkgRSIxsJEZcMGF44BdF4IN5E7WiJT+PviWrTYQxSw3j\/auBi+ub4IYl1cqBsSAGAgZUAATMqJy6hiQQa1ngODi53941D78tqtjUG6GFZcWS\/faiDM3pUdQrRgQA1llQAFMVmdOdouBFjDA7kuzhuEW0ScfOmNPnlm2bz63cv7FH4uxgS9TfoMxsGuX2ZEjZiMjG8xxuVsJAwpgyrIkBTEgBhrNgP+umZGBld5PTC\/Eh3hXSmaNPHPj+lQqBsRAfhhQAJOfuZQnYiATDHBbyL3IDoNHBjpsbHDlu1oIYth1acaZG8YSxIAYaCEDTR5KAUyTCVb3YkAMlGeAJ5Buv67fdl3TZz\/1A1utWWduylsiDTEgBrLCgAKYrMyU7BQDOWGAHZZiroxGOzGl6ou1k1wMJDAgUc4ZUACT8wmWe2IgjQxwiyjJLp17SWJlA8smJsz27TM7eXIDkyDXizGgAKYYM5KLATHQNAa4ReQHMVv7C0YZedMGbXXHGk8MiIGmMqAApqn0qnMxIAaKMUCw8nNv32YH3lCwD75lm1Eupiu5GBADYiBkQAFMyIjKYiAfDGTGi6GezJgqQ8WAGEgRAwpgUjQZMkUMiAExIAbEgBiojIENH8Ds3LnTQGV0SatiBqQoBsSAGBADYqCJDGzoAIbA5dixYwbIN5Hn1HU9NTVlv\/mbv2mkqTOuDoPwR37VQWCLm+Z1vqAxr77JL2Y3O8jrfDEDeQ1g8E0owQAX9ac\/\/ekSGtmskl\/Zmre8zhezkFff5Bezmx3kdb6YAQUwsCCIATEgBsSAGBADZpYdEhTAVDhXx48ftzzBuZ0nn\/BFfmXrOs3rfOlabMx1ePHiRQPw2Wzk9Vp0fuUxVQBTZlavu+462717t+3fv9\/27t2bG+APrpPKr\/TPK\/Ok+Ur\/PPm\/S5qz2ubL5\/COu++2f\/aXf2l7o9SXNyOf5\/liDWMt4zMkT1AAU2Y2mfRDhw7Z4cOHBXGga0DXgK6BFl4D\/+Z3fsfe99nPivM6OWcNK7PUZbJaAUwF00YQs2fPHhPEga6BvF8D8k\/XeP6uAdawCpa6zKls6ADGPT7NI9TkMzd7MlgMiAExIAbEwAZlYEMHMMw5gQsgL4iBdjOg8cWAGBADYqAyBjZ8AFMZTdISA2JADIgBMSAG0sSAApgqZoNbTaCKJplQxSdglglzqzYyj77hE6iajBQ2wA+QQtPqMgmfQF2dpLhxHn3DJ5Bi2msyDZ9ATY1T3EgBTIWTw+RzqwmQr7BZ6tXwBZ8A+dQbXKWBefWJ+QJZ9w\/78QOQr3J6U6uOL\/gEyKfW0BoNy6tPzBfIk3\/4gk+AfI1TnspmqQpgUsnQBjKKC3wDuStXxYAYEAOJDOizMJGW1AkVwKRuSlpvEFE5aP3IGrEWBvThWgtrrW2jOWot340ajc9B0Kj+WtjPhhxKAYw37Vy4IVw1H0iujryTZyF1dvupbzf+AOp9eRby2BzC2Y0cv1w5Sym2h8iS\/bI1vwxwXWb196rcrOAXwMdyulmpd\/7gE\/ms2F2JnQpgPJaY3BCu2k0+9eSdPAspNofIgt2V2Bj6RbmSdmnXwY8Qoc1ch+iEcpXTw8CGmaP0UC5LAgbcNchnBfmgOtNFBTCZnj4ZX44B9wvr0nL6WanHHz6QsmLvRrQzz3OEb8ypS8kLYqDVDCiAaTXjGq9lDLDAAwZ0Kfmsg0UjT\/40YD5S10We54hrD0C6S8kLYqDVDCiAqZBxflH5UALkK2yWejV8wSdAPvUGy8CYAebLIRZk9AfXnPODfEbdSDTb+UWaqCBhqhjg+mOuAPlUGVeHMfiCT4B8HV2lrqkCmCqmhMkHVTTJhCo+gUwYW4ORTfetBpvqaYI\/PurpKw1tnS9psKVRNjifXNqoftPUD76lyZ5G2IJPoBF9pakPfAJpsqkRtiiAaQSL6kMMiAExIAbEgBhoKQMKYFpKd1MGU6diQAyIATEgBjYcAwpgNtyUy2ExIAbEgBgQA9lnoP4AJvscyAMxIAaayACHB8Puncyl1Pt5V06S+XXUJwEdB+pdntSVXYrMRzG5r6O8GBAD7WdAAUz750AWiIGmM9DoRZn+khA6gk41hwfRd6Ad8Pv0y+ST4Ou7PH26fLmUPqvRL9ef6sVAMQYkr48BBTD18afWYmDDMsBCH6KahT9J1+\/PJzbURY96X+7ySXWhzOmSOtCfIAbEQHYYUACTnbmSpWIgUwwQGLjAIcnwUnVOnz7Io+vylAFl5OQBeWTkSwE9gA6pA2UHZJX05fSzmcpqMZBtBhTAZHv+ZL0YaAgDLNY+\/E6dHBl50mbABQ2M4eCPQ31S2dcNdXx98uXq0RHEgBjIBgMKYLIxT7JSDDSNAQIAFnYfyBiQ1MldHjmgHAJd6ioBbUM92ocIdfwyfTh98n4dcr+svBgQA\/liQAFMvuZT3oiBhjJAEEBgAMj7nVMO4deXy9PW12GMEH49eepdSt7vgzwygE4SqHOg3uVJKQtiQAxkhwEFMNmZK1naUAbUWSUMsLATGIBK9H0d2tDel5XL08ahlK7ToX8fTl6srasnRYfUgbIDfSJ3ZaViQAykjwEFMOmbE1kkBlLFAIu5Q7MNc+OQhmMhSwoqkIFQX2UxIAbyzYACmDbNr4YVA61mgAAgBDaw+IdyZNQB8g7oIasUtAvbUEae1Adyh6T6VshK2deK8TWGGBADlTGgAKYynqQlBjLNgAsKwtQ5VUrOgu6AHm1cSr4c0KV9qFdMhhz4+pTpx5e5PHXAlUul6Dmg5\/KkrlxsHOoFMSAG2s7AqgEKYFapUEYMiIEkBljQHZLqK5HR3um5PCnw5ZR9+HUu76e+Lnm\/zuV9OfliQJ86UkEMiIH0M6AAJv1zJAvFgBgQA2IgLQzIjtQwoAAmNVMhQ8SAGBADYkAMiIFKGVAAUylT0hMDYkAMtJ8BWSAGxMBlBhTAXCZCiRgQA2JADIgBMZAdBhTAZGeuZKkYaD8DskAMiAExkBIGFMCkZCJkhhgQA2JADIgBMVA5AwpgKudKmu1nQBaIATEgBsSAGIgZ+P8BAAD\/\/yVtDsEAAAAGSURBVAMAoQysQ6fID6UAAAAASUVORK5CYII=","height":337,"width":560}}
%---
%[output:1a537a65]
%   data: {"dataType":"text","outputData":{"text":"[12:31:44][INFO]  Ro5 を破る承認薬のうち違反が多い 5 種:\n","truncated":false}}
%---
%[output:0238adf7]
%   data: {"dataType":"text","outputData":{"text":"[12:31:44][INFO]    AMPHOTERICIN B          MW  924.1  LogP  0.71  HBD 12  HBA 17  違反 3\n[12:31:44][INFO]    SIROLIMUS               MW  914.2  LogP  6.18  HBD 3  HBA 13  違反 3\n[12:31:44][INFO]    EPIRUBICIN              MW  543.5  LogP  0.00  HBD 6  HBA 12  違反 3\n[12:31:44][INFO]    PACLITAXEL              MW  853.9  LogP  3.74  HBD 4  HBA 14  違反 2\n[12:31:44][INFO]    DOCETAXEL ANHYDROUS     MW  807.9  LogP  3.26  HBD 5  HBA 14  違反 2\n","truncated":false}}
%---
%[output:23b82ab0]
%   data: {"dataType":"text","outputData":{"text":"[12:31:46][INFO]  --- F02 | セクション 6: まとめ  [Foundation L1] ---\n","truncated":false}}
%---
%[output:33cc4d4d]
%   data: {"dataType":"text","outputData":{"text":"[12:31:46][INFO]  1. 記述子は構造から決まる数。分子式からの手計算、-OH・-NH の数え上げで検算できる。\n","truncated":false}}
%---
%[output:9047d8c1]
%   data: {"dataType":"text","outputData":{"text":"[12:31:46][INFO]  2. 同じ名前の記述子でも、出どころ（計算式）が違えば数が違う。LogP と HBA で確かめた。\n","truncated":false}}
%---
%[output:2e2a7f93]
%   data: {"dataType":"text","outputData":{"text":"[12:31:46][INFO]  3. Ro5 は 4 つの比較を足しただけ。手書きの論理式で再現でき、通過は保証ではなく目安。\n","truncated":false}}
%---
%[output:9a0b7e65]
%   data: {"dataType":"text","outputData":{"text":"[12:31:46][INFO]  4. 塩は SMILES に対イオンが付く。親分子で計算した値とは、LogP がずれる。\n","truncated":false}}
%---
