%[text] # F01: 分子を作る・描く・読み書きする
%[text] **化学での問い:** 構造式を計算機に渡し、描いて確かめ、ファイルに保存して読み戻すには、どうすればよいか。
%[text] **計算機での表現:** SMILES（構造を書いた 1 行の文字列） -\> 分子オブジェクト -\> SDF ファイル
%[text] **検算の考え方:** 「描けた」だけで安心しない。分子式と分子量を既知の値と照合し、ファイルに書いて読み戻した分子が元と同じ構造かを、正規 SMILES（同じ分子なら同じ文字列になる形）で確かめる。
%[text] **前提:** 追加ツールボックス不要（MATLAB 単独で実行できる）
%[text] **使う素の RDKit 呼び出し:** docs/cookbook.md の §1（SMILES から分子）・§2（分子から SMILES）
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
logSection("F01", "セクション 0: セットアップ", "Foundation L1"); %[output:66fc8733]
emk.setup.initPython(); %[output:6ef02487]
runDir = makeRunDir();   % result/runs/<タイムスタンプ>/ を作成（出力はここへ）
logInfo("F01: セットアップ完了 -- 出力先: %s", runDir); %[output:883a7e7e]
%%
%[text] ## セクション 1: SMILES から分子を作る
logSection("F01", "セクション 1: SMILES から分子を作る", "Foundation L1"); %[output:59c048a1]
%[text] **化学での意味:** 構造式。SMILES は原子を順にたどって書いた 1 行の文字列である。"CCO" エタノール、"c1ccccc1" ベンゼン、"CC(=O)Oc1ccccc1C(=O)O" アスピリン
%[text] **計算機での表現:** 分子オブジェクト（原子と結合のグラフ）。文字列のままでは計算できない。
%[text] **罠:** RDKit は不正な SMILES で例外を出さず、None を返す。空文字は不正ではなく、原子 0 個の分子になる（cookbook §1）。`emk.mol.isValid` は、どちらも「有効でない」と判定して false を返す。
testCases = ["CCO", "c1ccccc1", "INVALID_XYZ", "C(CC", ""];
logInfo("--- SMILES の検証 ---"); %[output:404e4de2]
for i = 1:numel(testCases) %[output:group:88255c5d]
    raw = py.rdkit.Chem.MolFromSmiles(testCases(i));
    if isa(raw, "py.NoneType")
        rawText = "None";
    else
        rawText = sprintf("原子 %d 個", double(raw.GetNumAtoms()));
    end
    logInfo("  %-14s  素の RDKit: %-10s  isValid = %d", """" + testCases(i) + """", rawText, ... %[output:125f4a97]
        emk.mol.isValid(testCases(i))); %[output:125f4a97]
end %[output:group:88255c5d]
%[text] **検算:** 有効な 2 つは true、壊れた 3 つ（不正、未閉環、空文字）は false。
expected = [true true false false false];
actual = arrayfun(@(s) emk.mol.isValid(s), testCases);
if ~isequal(actual, expected)
    error("f01:validCheck", "isValid の判定が期待と違う");
end
logInfo("検算 1: 有効 2 件、無効 3 件（空文字を含む）"); %[output:0b3fd3a7]
%%
%[text] ## セクション 2: 描いて、既知の値で確かめる
logSection("F01", "セクション 2: 描く", "Foundation L1"); %[output:163034e0]
%[text] 図は人が目で確かめる手段である。数値による確認（分子式・分子量を表の値と照合する）は、セクション 5 で行う。ここでは構造が意図したものかを目で見る。
names = ["ethanol", "benzene", "aspirin", "caffeine"];
smiles = ["CCO", "c1ccccc1", "CC(=O)Oc1ccccc1C(=O)O", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"];
figure("Name", "F01 分子グリッド"); %[output:2e531f94]
tiledlayout(2, 2); %[output:2e531f94]
for i = 1:numel(smiles) %[output:group:47c7161e]
    nexttile; %[output:2e531f94]
    emk.viz.draw2d(emk.mol.fromSmiles(smiles(i)), Title=names(i));
end %[output:group:47c7161e]
%%
%[text] ## セクション 3: 正規 SMILES -- 同じ分子は同じ文字列にする
logSection("F01", "セクション 3: 正規 SMILES", "Foundation L1"); %[output:564bf27d]
%[text] **化学での意味:** 同じ分子でも書き方は無数にある（"OCC"、"CCO"、"C(O)C" はすべてエタノール）。
%[text] **計算機での表現:** 正規 SMILES。RDKit が原子の順序を一意に決めて書き直すので、同じ分子は必ず同じ文字列になる。データベースの検索と重複検出の主キーに使える。
%[text] 素の RDKit では MolToSmiles を使う（cookbook §2）。戻り値は `py.str` なので string() で包む。
variants = ["OCC", "CCO", "C(O)C"];   % すべてエタノール
canon = strings(size(variants));
for i = 1:numel(variants) %[output:group:6fd33645]
    canon(i) = string(py.rdkit.Chem.MolToSmiles(py.rdkit.Chem.MolFromSmiles(variants(i))));
    logInfo("  入力: %-8s  ->  正規形: %s", variants(i), canon(i)); %[output:83264299]
end %[output:group:6fd33645]
if numel(unique(canon)) ~= 1
    error("f01:canonCheck", "同じ分子の別表記が同じ正規 SMILES にならない");
end
logInfo("検算 2: 3 つの表記は同じ正規 SMILES（%s）になる", canon(1)); %[output:7c82df25]
%[text] 逆に、別の分子は別の文字列になる。ベンゼンとの比較:
benzene = string(py.rdkit.Chem.MolToSmiles(py.rdkit.Chem.MolFromSmiles("C1=CC=CC=C1")));
logInfo("  Kekule 表記 C1=CC=CC=C1 の正規形: %s（芳香族の小文字表記に直る）", benzene); %[output:884f6e7d]
%%
%[text] ## セクション 4: ファイルの往復 -- SMILES リスト -\> SDF -\> 読み直し
logSection("F01", "セクション 4: ファイルの往復", "Foundation L1"); %[output:318b72ad]
%[text] SMILES リストは、構造だけの軽いテキスト。SDF は、原子座標や項目を持てる標準の交換形式。
%[text] 書いて読み戻した分子が元と同じかを、正規 SMILES で確かめる（往復検算）。
smiFile = fullfile(runDir, "sample_molecules.smi");
writelines([ ...
    "# F01 sample SMILES list", ...
    "CCO            ethanol", ...
    "c1ccccc1       benzene", ...
    "CC(=O)Oc1ccccc1C(=O)O  aspirin", ...
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C  caffeine", ...
    "INVALID_SMILES  bad_entry" ...
], smiFile);
molsIn = emk.io.readSmilesList(smiFile);     % 不正な行は警告してスキップされる %[output:3ef50756]
logInfo("SMILES リストから %d 分子を読み込んだ（ファイルの有効行は 4、不正行は 1）", numel(molsIn)); %[output:12598af3]
if numel(molsIn) ~= 4
    error("f01:readCheck", "有効な 4 行が読み込まれていない");
end
sdfFile = fullfile(runDir, "sample_output.sdf");
emk.io.writeSdf(molsIn, sdfFile); %[output:7815a9a6]
molsBack = emk.io.readSdf(sdfFile); %[output:94faf18a]
if numel(molsBack) ~= numel(molsIn)
    error("f01:roundTripCount", "SDF から読み戻した件数が合わない");
end
toCanon = @(m) string(py.rdkit.Chem.MolToSmiles(m));
for i = 1:numel(molsIn)
    if toCanon(molsIn{i}) ~= toCanon(molsBack{i})
        error("f01:roundTripSmiles", "分子 %d が往復で変わった", i);
    end
end
logInfo("検算 3: SDF の往復で %d 分子の正規 SMILES がすべて一致", numel(molsIn)); %[output:2c38da12]
%[text] 立体化学をもつ分子や、金属を含む分子では、往復で変わることがある。必ず検算する。
%%
%[text] ## セクション 5: 付属データセットを読んで、表と構造を照合する
logSection("F01", "セクション 5: 付属データセット", "Foundation L1"); %[output:3f41b6d1]
%[text] data/list/ に付属する日用化学品 30 種（PubChem CC0）。表には分子式と分子量の列がある。
%[text] 表の値と、構造から RDKit が計算した値が一致するかを確かめる（データの検算）。
db = readtable("data/list/everyday_chemicals.csv", TextType="string");
nDb = height(db);
valid = arrayfun(@(s) emk.mol.isValid(s), db.SMILES);
if any(~valid)
    error("f01:invalidSmiles", "不正な SMILES: %s", strjoin(db.CommonName(~valid), ", "));
end
logInfo("日用化学品 DB: %d 件、不正な SMILES は 0 件", nDb); %[output:905295c3]
dbMols = cell(1, nDb);
formulaRdkit = strings(nDb, 1);
massRdkit = zeros(nDb, 1);
for i = 1:nDb
    dbMols{i} = emk.mol.fromSmiles(db.SMILES(i));
    d = emk.descriptor.calculate(dbMols{i}, ["MolWt", "MolFormula"]);
    formulaRdkit(i) = string(d.MolFormula);
    massRdkit(i) = d.MolWt;
end
formulaOk = formulaRdkit == db.MolecularFormula;
massOk = abs(massRdkit - db.MolecularWeight) < 0.05;
logInfo("検算 4: 分子式が表と一致 %d / %d、分子量が一致（差 0.05 未満）%d / %d", ... %[output:group:18ba5ee9] %[output:16c20df5]
    sum(formulaOk), nDb, sum(massOk), nDb); %[output:group:18ba5ee9] %[output:16c20df5]
for i = find(~(formulaOk & massOk))'
    logWarn("  不一致: %-14s 表 %s %.2f / RDKit %s %.2f", db.CommonName(i), ...
        db.MolecularFormula(i), db.MolecularWeight(i), formulaRdkit(i), massRdkit(i));
end
%[text] **読み方:** 不一致があれば、表の誤りか、SMILES の誤りか、表記の違い（塩・水和物など）を疑う。
dbSdf = fullfile(runDir, "everyday_chemicals.sdf");
emk.io.writeSdf(dbMols, dbSdf); %[output:6938af76]
dbBack = emk.io.readSdf(dbSdf); %[output:15fb1eb9]
logInfo("SDF に保存して読み戻した件数: %d / %d", numel(dbBack), nDb); %[output:9b37dd31]
if numel(dbBack) ~= nDb
    error("f01:dbRoundTrip", "全件が往復していない");
end
%%
%[text] ## セクション 6: まとめ
logSection("F01", "セクション 6: まとめ", "Foundation L1"); %[output:69b2f3b4]
logInfo("1. 不正な SMILES は例外にならず None になる。emk.mol.isValid で必ず確かめる。"); %[output:1914f622]
logInfo("2. 同じ分子は、正規 SMILES にすれば同じ文字列になる。重複検出や往復検算に使う。"); %[output:2573220a]
logInfo("3. ファイルに書いて読み戻したら、正規 SMILES で元と同じか確かめる。"); %[output:547f6d8c]
logInfo("4. 表の値と構造から計算した値を突き合わせると、データの誤りが見つかる。"); %[output:397b0e1d]
logInfo("出力ファイルは: %s", runDir); %[output:374275e1]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:66fc8733]
%   data: {"dataType":"text","outputData":{"text":"[07:24:06][INFO]  --- F01 | セクション 0: セットアップ  [Foundation L1] ---\n","truncated":false}}
%---
%[output:6ef02487]
%   data: {"dataType":"text","outputData":{"text":"[07:24:06][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:883a7e7e]
%   data: {"dataType":"text","outputData":{"text":"[07:24:06][INFO]  F01: セットアップ完了 -- 出力先: result\\runs\\20261223_072406\n","truncated":false}}
%---
%[output:59c048a1]
%   data: {"dataType":"text","outputData":{"text":"[07:24:06][INFO]  --- F01 | セクション 1: SMILES から分子を作る  [Foundation L1] ---\n","truncated":false}}
%---
%[output:404e4de2]
%   data: {"dataType":"text","outputData":{"text":"[07:24:07][INFO]  --- SMILES の検証 ---\n","truncated":false}}
%---
%[output:125f4a97]
%   data: {"dataType":"text","outputData":{"text":"[07:24:07][INFO]    \"CCO\"           素の RDKit: 原子 3 個      isValid = 1\n[07:24:07][INFO]    \"c1ccccc1\"      素の RDKit: 原子 6 個      isValid = 1\n[07:24:07][INFO]    \"INVALID_XYZ\"   素の RDKit: None        isValid = 0\n[07:24:07][INFO]    \"C(CC\"          素の RDKit: None        isValid = 0\n[07:24:07][INFO]    \"\"              素の RDKit: 原子 0 個      isValid = 0\n","truncated":false}}
%---
%[output:0b3fd3a7]
%   data: {"dataType":"text","outputData":{"text":"[07:24:07][INFO]  検算 1: 有効 2 件、無効 3 件（空文字を含む）\n","truncated":false}}
%---
%[output:163034e0]
%   data: {"dataType":"text","outputData":{"text":"[07:24:07][INFO]  --- F01 | セクション 2: 描く  [Foundation L1] ---\n","truncated":false}}
%---
%[output:2e531f94]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeydCZwVxbWHT7ODoqyCElE2F1yCiMYoIvJDxSDE6MOIghqfD4wbGpNonkaHFxOXGJW4m6gJ4hJQYwT3aEBRE3dFlE0QBEFQdkRZX5++9Nw7w3TPvXN7qe7+5kfdrq6qrjrnK6bnf6urqutt5QcCEIAABCAAAQgkjEA94QcCEIAABCAAgRIJUDxuAgiYuHuA9iEAAQhAAAIQKJkAAqZkZFwAAQhAIH4CWACBrBNAwGT9fwD+QwACEIAABBJIAAGTwE7DZAjETwALIAABCMRLAAETL39ahwAEIAABCECgDgQQMHWAxiXxE8ACCEAAAhDINgEETLb7H+8hAAEIQAACiSSAgKlTt3ERBCAAAQhAAAJxEkDAxEmftiEAAQhAAAJZIhCgrwiYAGFSFQQgAAEIQAAC0RBAwETDmVYgAAEIQCB+AliQIgIImBR1Jq5AAAIQgAAEskIAAZOVnsZPCEAgfgJYAAEIBEYAARMYSiqCAAQgAAEIQCAqAgiYqEjTDgTiJ4AFEIAABFJDAAGTmq4025HOnTuHbmAUbYTuBA1AIAEE+F1LQCdlwEQETAY6OS4Xt7vJxWUI7UIAAhCAQOoIIGBS16U4BAEIQAACEEg\/gSwJmPT3Zkwe6kiLG1wT9Fzj7lHjGvRcg8bdoOduKEzTePX0wjTN03MCBCAQPQH9\/XNDYetumh7ddDeuRw2F6XruhprSC9M0Xr1sYZrm6TkhGwQQMNno59C81BvG3LlzxQ16ro3peeFR45qn6Ro0rmka9NwNhekar55emKZ5eq51ECAAgWgJ6O+fG9zfQz26aXrUc9cqjWuaBo1rusbdoOcaNM9N06Oea7oGjWuaBo1XTytM1zxCUATMrAcBY2a\/JMoqvZG4wc9wvbnUlO9eq8fCfK\/yhWWIQwACZhHQ32M3FFrm9\/us5Qvz9dwNxdThltVjYXni6SaAgEl3\/0bind54CkMpjeoNp67XltIOZSEAgWgIFP4+a7y2Vt17QGE5va4wFObVFC8sq\/GaypCWPgIImPT1aawe6c0oVgNoHAIQMIZAbfcDza9NcGiZUhwqtXwpdVPWLAIIGLP6I3HW6M1Hbxhu0HPXCY1runte09Eto+U01FSmMK16eT0vzCcOgeAJUGNNBPT31Q3u76Ee3TQ96nlN1xamaTk3aLpe457rUc813StovpZzg557lSU9XQQQMOnqz1i80RuGG6oboOma5h41rqHwXOOFoXp+9fPqZTVfg6brkQABCIRLQH\/XCkNhazWla1r1Mnqu6YVB0zR4pWmeG7RMYVzPNbhpHNNPAAGT\/j7Gw4QTwHwIQAACENieAAJmeyakQAACEIAABCBgOAEEjOEdFL95WAABCEAAAhAwjwACxrw+wSIIQAACEIAABGohYLyAqcV+siEAAQhAAAIQyCABBEwGOx2XIQABCEAg9QRS7yACJvVdjIMQgAAEIACB9BFAwKSvT\/EIAhCAQPwEsAACIRNAwIQMmOohAAEIQAACEAieAAImeKbUCAEIxE8ACyAAgZQTQMCkvINxDwIQgAAEIJBGAgiYNPYqPsVPAAsgAAEIQCBUAgiYUPFSOQQgAAEIQAACYRBAwIRBNf46sQACEIAABCCQagIImFR3L85BAAIQgAAE0kkgHAGTTlZ4BQEIQAACEICAIQQQMIZ0BGZAAAIQMI2AZVliWekIprH1sof04gkgYIpnRUkIQAACmSHQtWtX2bp1a2pCt27dMtN3WXEUAZOVnsZPCEAAArUSyBV44IEHZOXKlbmTlHyuXr1axo0blxJvcEMJIGCUAgECEIAABCoJnHHGGbJ06dLK8zRElixZIsOHD0+DK\/iwjQACZhsIDhCAQPwEsCB+AlOnTpX58+dLvXrp+vNgWZYsXLhQJk+eHD9kLAiEQLr+hwaChEogAAEIZJfAkUceKR07dkwlgA4dOsjRRx+dSt+y6BQCJou9js8eBEiGQLYJzJkzR956661UQ3j33Xdl5syZqfYxK84hYLLS0\/gJAQhAoBYCulLn4IMP9i11yimniOnBz4EePXrIPvvs41eEvIQQQMAY1FGYAgEIQCAuAiNHjnSWTNfW\/vjx48X0UJsPujz83HPPra0Y+YYTQMAY3kGYBwEIQCBsAhMmTJBHH3007GaMqv\/xxx\/PnM9GdUAAxhQImABqowoIQAACEEgcAX0klLZl07V1gi6rHjJkSG3FyDeYAALG4M7BNAhAAAJhE\/j3v\/8tc+fOlfr164fdlFH16zJxXS6uy8bLNowKYiGAgIkFO41CAAIQMIPA97\/\/fenUqZMZxkRshS4X12XjETdLcwERQMAEBJJqIAABCMREoM7N6siLjsDUuYIUXKjLxmfPnp0CT7LnAgIme32OxxCAAARk8+bN0qVLF\/ne976XaRq6bHyvvfaSTZs2ZZpDEp1HwCSx17AZAiYRwJZEEmjQoEFRy6YT6VyJRuuy6oYNG5Z4FcXjJoCAibsHaB8CEIBAxAQmTpwoy5Yti7hVs5v76quvZNKkSWYbiXVVCCBgquDgJIEEMBkCECiRwODBg6VNmzYlXpXu4q1atZJBgwal28mUeYeASVmH4g4EIAABPwK8C8ibThbeBeXtffJyEDDl9hnXQwACEEgQgZ49e4pOWk2QyZGZqpOaDznkEFm3bl1kbdJQ3QkgYOrOjishAAEIJIrAwoULZcqUKYmyOWpjX331VWnbtm3UzWayvXKdRsCUS5DrIQABCCSAwJYtW2T33XeXPn36JMDa+Ew8\/PDD5Re\/+IUoL+HHaAL1jLYO4yAAAQhAIBAC+qoA\/igXovSOjx49OnOvVvCmYW4OAsbcvsEyCEAAAoEROPvss8WyrMDqS3tFP\/nJT9LuYuL9Q8AkvgtxAAIQSCKBKG22LEvuvffeKJtMfFv33Xcfgs\/wXkTAGN5BmAcBCECgHAIfffSRfPDBB+VUkdlrp0+fLtOmTcus\/6Y7joAxvYewDwKhEKDSLBDYsGGD7LfffnLAAQdkwd3AfezevbsceOCB8u233wZeNxWWTwABUz5DaoAABCBgJAFdDvzss88aaVtSjHrxxRdZVm1oZyFgDO2YtJuFfxCAQLgE9AWFP\/3pT+W4444Lt6GU196vXz9Rjsoz5a4mzj0ETOK6LFkG9+7dW+rVqyfNmzdnQlyyug5rE05Af++uu+66hHthhvnXX3+9cx8zwxqscAlkVMC47nMMk4BuCPXhhx86G0KtWbPG2Z7bsiz55ptvwmyWuiEAAZvAaaedZn\/yLygCQ4cODaoq6gmIAAImIJBUkyfQqVMn562ur732mqxcubIyo1mzZqLDsOPHj3dGY5YuXVqZRwQCEAiOgGVZ8uCDDwZXITXJQw895Ny3Mo\/CIAAIGIM6I+mmtGjRQho1aiTz5s2TiRMnerpzxhlnOEJGl3ZaliW6VNGzMBkQgEBJBJo0aSJvvvlmSddQuDgC77zzjjRu3Li4wpQKnQACJnTE2WjAsnLf+HTZZrEe9+\/fX7788kv57ne\/K2PGjCn2MspBAAI+BPRLRK9evXxKJDorVuMPOuggadq0aaw20HieAAImz4JYHQhYliU6S18fDQ0cOLDkGlq3bi2bNm2SESNGOMOzOlem5Eq4AAIQcAi0adNGVq9e7cT5CIeAPhZv1apVOJVTa0kEEDAl4aKwS2CPPfaQU045xXkU9NJLL7nJdT7qtxoVQX\/\/+98dIbNkyZI618WFEAiNgOEVDxs2zHAL02He8OHD0+FIwr1AwCS8A6M2f6eddnKeAc+fP190Mm7Q7bvzY3T7c8uy2AI9aMDUl1oClmXJLbfcklr\/THJMH3lbFi\/GjLtPEDBx90CC2rcsSyZMmBDJttr6WGr58uVyyCGHiO7BkCBMYZpK3RDwJHDSSSd55pERPIEf\/ehHwVdKjSURQMCUhCubhS3LkmOOOcZ5XBTlrp4tW7Z0xNLFF1\/sPFbaumZNNjsAryFQCwHLsuSxxx6rpRTZQRJ4\/PHHnftSkHVSV2kEEDCl8cpM6S1btkj79u3FfaTzwgsviMTkvS5b1Pkx1uTJYt8xRD79VPiBAARyBHbYYQd55ZVXcid8Rkrg9ddfZ1VSpMSrNoaAqcqDM5vAwoULpX79+nLDDTfI2LFj7RRD\/g0aJPYwkEjnzmIbZohRmAGB+AnoKzvityJ7Fhx22GHSoEGD7DluiMdJEjCGIEu3GZZl2QMcn9o6Yasz+mKkt\/bokJx8skiTJiIVFUaaiFEQiIKAftFYt25dFE3RhgcB3fpB3zvlkU1yiAQQMCHCTVLVlmU52\/\/ro5pEfJuzh81F36l05ZXiPFYaOVL4gUDWCOyzzz5Zc9lIf83vByOxlW0UAqZshMmtQDeQa9u2rYy0\/\/ircPHb\/t9YL3X4dutWkbvvFkfIzJ0r\/EAgCwR0knttr+Ho0aNHFlCE7mNtHHXbB+2P0A2hgSoEEDBVcGTnZPbs2dKwYUO544477L\/99h\/\/NLiuQqZbN5F77kmDN\/gAAV8CK1askO7du\/uWef\/990W3I\/AtFEFmkpvQnXeVo58P++67r2h\/+JUhL3gCCJjgmRpfo2VZ8tVXXznzXIYMGWK8vSUZuHmziO5Gqu8rqago6VIKQyBpBGbOnOlrso6s6us6fAuR6UtAR1aUo1+hWbNm+WWTFxIBBExIYE2s1rLy81x09ryJNgZiU7NmIuvXi1x1lTiPlc44Q\/jJMoH0+r7ZFuy6jNrPw40bN8pNN93kV4Q8DwJ\/+MMfZMOGDR65ueQdd9xRtB9yZ3xGSQABEyXtmNr68ssv7b\/jlvPSxETOc6krt3r2f299rGQPtctee3nXcsklIm3aiHTpIvLII9uXO\/VUEQ3b5+TS+eNQExnSIiQwdepUz9Z0me+ll17qmU+GN4Gf\/\/znzqN2rxK6DwzixYtO+On2HT78RmghHgI6vGxZlrzxxhvO4yJdchmPJTG3OnGiiA7x6oTfXXbJG6MrmWw+MmmSyIMPilxzjcjQoWKrPZHbbpPKn7\/9TURDZUJBRNN9\/nhoSQIEwiSgy6iPPPJI3yZWrVrlvAbEtxCZVQjou95qm9dy+OGH24O99mhvlSs5iYoAAiYq0hG289JLL9l\/gy1nG359dvuDH\/wgwtYNbmrTJpGlS3MG\/utfIl9\/LTJjhsjs2SLHHZcTLzpis9tuIhdemCvHJwQSQEB\/z\/3ehaQvYf3xj38sCxYsSIA3ZpiovFq0aOFpjL4LSbl7FiAjdAIImNARR9tARUWFDB482PlWcOCBB4pItO0nprVjjhF7bFhk7723N\/mzz3Jpzz6bO\/IJgQQQ+Pvf\/+5r5fz582XPPff0LUNmjoA+Gpo3b17uxOPziSee8MghOSoC9aJqiHbCJbBo0SJn1OXqq6+WtWvXShPdpTbcJpNd++bNYo+p1+yDzp3RnDPP1E8CBBJBQEcDRo0a5Wnr7rvvLvpqkNWrV3uWIUNEd9bVR0N+Yu+iiy4S\/GtCbwAAEABJREFU5Q2veAmELmDidS8brZ933nnyySefOL9QlmVlw+kgvOzRw7uW9u3zj5vcUsq2enDzOELAAAIP6lwuHzuGDRsmO++8s08JsvRxW23iZNy4cYAygAACxoBOKNcE3YyuT58+5VaTvevfesvb5yVLRDp0qJqv82Oqh6olOINArAR0xaH+AfYz4ttvv3U2sPQrk9W822+\/3Xn87ud\/ixYtotoc0M8M8mwCCBgbAv8ySkBfP+Dn+siRfrnkQcBIArpvyZtvvulpW6NGjeT888\/3zM9yxgUXXOD7+P3dd9+tVeBkmV\/UviNgoiZOe2YQ0FVIL7wg9rO37e3p3DmX9utf5458QiBBBL755hs59NBDfS3Wnbhr3RPKt4b0ZT755JOybNkyX8d69uzprO70LURmZAQQMJGhpiGjCPTtK9K8uUjXriK6h4Yup37tNXFWJunqg7vuMspcjIFAKQR0Dsdpp53meUmrVq2c1YqLFy\/2LJOljKVLl8oPf\/hDaaMbWno4PnToUGeeoUc2yTEQqBdDmzQJATMI6GqM\/\/5vEd2Ibt99RY44QkT3itE3WvP4KO4+ov0yCTz88MO+NcyZM0e+853v+JbJSuauu+4quvGnn7+P1LRLt98F5IVOAAETOmIaMJrAn\/8s9teqqqFTp6omuxN3q6bmzjTv8cdzcT4hYBCBLVu2yGWXXeZpUZcuXeTuu+8W3cnXs1AGMtavXy\/33HOP7OXzupFf\/vKXojwzgCNRLiJgEtVdGBsZARqCQMIJWJblCJTnnnvO05NzzjlH9GWEngUykNGsWTP5bx2J9fD1xRdflLvsR8qWxRYVHohiS0bAxIaehiEAAQiES0DndgwYMMC3Ed38MqujC+q3+u8HqH\/\/\/rVO7vW7nrzwCCBgwmNbTs1cCwEIQKBsArpk+qOPPpJp06Z51qWvH6lfv75nfpoz1G\/138tHZffBBx9I48aNvYqQHiMBBEyM8GkaAhCAQNgE9t13X6ntvWhffPGF8yqSsG0xqX7LsuTzzz\/3NWm\/\/faTAw44wLcMmfERqFnAxGcPLUMAAhCAQMAEdFn12Wef7VnrLrvsIk888YToTr6ehVKUsXz5cvnHP\/4huvrIy62f\/OQnoty88kmPnwACJv4+wAIIQAACoRO4\/\/77ff8g6z4o7fUdYKFbEn8D7dq1c\/bB8bPkL3\/5i1+2Zx4Z0RFAwETHmpYgAAEIxEZg8+bNUq+e\/y3\/lltuEd3JNzYjI2hYX7Wgfvo1ddVVV4nyEn6MJuD\/v9lo0zEOAhCAAASqEvA+U\/GycOFCmTJlimchfRdQ06ZNPfPTkKETcv3eBfXqq6\/KjTfeWKvYSwOLpPuAgEl6D2I\/BCAAgSIJdOjQQfr27etbWje\/S+vcD\/Xr8ssv9\/W\/d+\/emZkL5AsiAZkImAR0EiZCICkEsNN8Au+++67vtvnXXXddakcfdBTq2muv9ewkfb3Cm2++Kbq5nWchMowhgIAxpiswBAIQgED4BHr06CH77LOPb0P6qMmy0rXzrIqX+fPn+\/rdrVs36dWrl28ZMs0hgIAxpy+wpGwCVAABCBRDYOLEib6PSfRR05577llMVYkpoy+u7Nixo6e9urR60qRJnvlkmEcAAWNen2ARBCAAgVAJnHDCCdK2bVvfNubNmye6k69voYRkNmnSRBYsWOBrbevWrWXgwIG+Zcg0iwACJsD+oCoIQAACSSGwadOmWnff1fkiGzduTIpLNdqpfv7ud7+rMc9NtCxLku6n60uWjgiYLPU2vkIAAhDYRkDfAzR37lz5z3\/+sy1l+8Oll16a+FGYhg0bys9+9rPtnduW8vbbb8vs2bOlQYMG21I4xECgTk0iYOqEjYsgAAEIJJ9Ap06d5LDDDvN1ZNSoUdKvXz\/fMqZmHnvssXLxxRf7mqeTdrt27epbhkwzCSBgzOwXrIIABCAQCYHXX39ddPmwV2O6a61OcPXKNzldX9Z48803e5qo83xeeeUVEc8SZJhMAAFjcu9gGwQgAIGQCegIjC4f1rkiXk299957idsbRpdNf\/jhh14uOa8K6Ny5s+jGdZ6FyDCaAALG6O7BOAhAIAMEYndxwoQJ0q5dO187dt11V9980zJr86d9+\/by6KOPmmY29pRAAAFTAiyKQgACEEgjgf\/6r\/+SIUOG+Lq2aNEi0eXIvoUMydT3OS1evNjXGvX55JNP9i1DptkEEDBm9w\/WQSB8ArQAAZvAXXfdVeuy6pUrV9olzf+3YsUKXyMty5I777zTtwyZ5hNAwJjfR1gIAQhAIBICP\/jBD3zbScoITG12smGdbzcnJhMBk5iuSq2hOAYBCBhC4Kmnnqp1FMYQU+tshmVZwisD6ozPqAsRMEZ1B8ZAAAIQiJfA1KlTa912P14L6966zuOZPHly3SvgSqMIIGCM6g6MgQAEIBAvgSOOOEL22GMP2bJlS7yGBNy6+qMvdDzqqKMCrpnq4iKAgImLPO1CAAIQMJTAAw88ILvssouh1tXNLF02PW7cuLpdzFU1Eog7EQETdw\/QPgQgAAHDCAwbNkxatmxpmFXlmdOiRQs5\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\/dBgyAAAKG\/wNlEViwYIH07t3bESpjxoyRQYMGydatW2XGjBkycOBAJ25ZqZn0VxYrLoZAWgisWrVKXnjhhbS4gx8JJYCASWjHxWn29OnTHcHSqlUrad26tUydOtURKqNGjarRLBU0lmXJU089VWM+iRCAQLIIWJYlxx57bLKMxtrUEUDAJKlLY7L122+\/FRUnlmU5x+7duzuCZfny5bLDDjtUWjV\/\/vwqozGVGXZERcynn34qF110kX3GPwhAIOkERo4cabwL9i2r0sYLLhD7\/lV5SiQFBBAwKejEsFz4+uuvRZ91N2nSRFq2bOmIFn1MZFlVHwm5IzIqbEaMGOGUU8Ej1X7OP\/98GTt2rKxevbpaDqcQgEDSCNx11132qOpmo83efXeRIUOMNhHjyiBQioApoxkuTQqBU3fw\/6sAABAASURBVE891Xk8NGDAAFm3bp2sWbPGESQVFRVVXFCBYlmW6Lewvffe2ymj5c8444wq5aqfrFy5UrTuNm3aVM\/iHAIQSBiBE04we6Xh\/\/2fyIwZCYOKuUUTQMAUjSobBf\/2t785YuTZZ5+Vtm3bVjrtjsZYliUqZnQkRh8L3X333dKgQYPKcsVEXnvtNVm2bJnUq8d\/v2J4UQYCphK48EKRiy821bqcXdOmif2lTGL+ofkwCPAXJAyqCa5z6NChVazXRz6WZTmPknRlkYoWFTBVCtXhxLIseeCBB2T48OF1uJpLIAABEwj88Y8iY8aYYIm\/DQcc4J9PbjIJIGCS2W+hWK2PgO69997KuvVxkj4SUtGyefNm6dChQ2VeEJHTTz9dRo8ebX87qjqnJoi6qQMCEMgTCDN20klh1l63urdurXrdBx+I3H57Ls3+7pSL8Jl4AgiYxHdhcA6ceeaZ0rRp08oKH3nkkcp4WJHOnTs7j6wsCxETFmPqhUCYBB57TOSnPw2zhdLqbtlSZN99c9ecdVbuqJ8qanS0SI\/9+omccoqmEpJMAAGT5N4L2PbH9E4UcJ3FVqejPI0aNZKNGzcWewnlEkMAQ9NO4K67zPBQvwetWFHzxN2rr87b+NJLIuPHi7RuLXLPPfl0YskigIBJVn+l2toNGzaIipgvv\/wy1X7iHATSRuDUU+P3SNcSrFzpbcfkyWI\/rpYqP199JXLFFcmYx1PFcE4cAggYBwMf9913n\/z4xz+OHYSOxJx88sn28+ptD6wDsIgqIACBcAk8\/HC49fvV\/uyz4giTTZtEdt5ZPH+mTBHRx0c77VR11GXZMhHd\/UFHbz7+2PNyMgwkgIAxsFPiMEn3c1ERE0fb1ducYt9pLtBtM6tncA4BCBhJQB\/FVFTkTVMxkD8LL3bggSLr1+eESbGt6D6agweLI3oWLBDnR+fNqLj57LPnnVFgHQ12MvgwmgACJvTuSUYDm+yvL82aNYvVWN3Z0zXAspjU67LgCIEkEBg9ujQhUa5PN9xwg\/TpM0Z+9KPSa2rfXuSLL0T22ENk1qz89fp+p3\/961\/SuHFj0Veo5HOImUgAAWNir8Rg08477xxDq\/kmdfJu4SOsO+64I59JDAIQMJ7A5s0iUe1NaVmWDBw4UG67reYXyBYDa5ddcoJr7tz3ndWX+iVOrzviiCPsR01b5ZZbbpEuXbpoEiEuArW0i4CpBVBWsnXDujh9\/Z\/\/+R\/nfUtqw3PPPSfnnnuuRgkQgEBCCKh40Umxhd89bJ3hLFeePj0YJz777DNnU02dK7fffvsFUumAAd+1H0OtlyuvvFIOKNjx7rLLLpNPPvnEftRk2T6w5joQ2AFXgoAJGGgSq\/voo49ksD4UjtF43ZXXbf7WW291oxwhAIEEEWjVSuT88\/MG67ySE04Q+\/4ithDIBR3UuPxyka+\/lpJ+7rnnHunYsaPzfraSLiyy8HXXXeeM6nTt2tW9wjmqWNJXn5ygjjgpfJhCAAFjSk\/EaMewYcNibD3X9JYtW3IR+\/Opp56yPw34V7++2F\/NRHSNqK7RNMAkTICA6QR0kmyhjbrCxx7IsB\/L5B7ZaNzWCqK\/UjfdNEH2339\/W9xYTtA5KCpUCq\/XePv27eXwww+366i2xa5mBhhUxMyZM0d69erlvKjWrVrnxRhzX3KN4igIGP4TyLvvvhs7BX2erUboXBjLsjQab7BvqqIP9XVnYt2R+De\/idceWs8egYR4\/NBDIvroyDW3efOcUHHPvY6NGon87GdD5MMPP3SEiY50PP\/88zJixAj5\/PPPZdSoUdKuXTtn1GXJkiWO0PGqK+j0t956i60cgoYaQn0ImBCgJq3K5nrHidFonTz317\/+1bFA58LcdtttTjzWj+oP7fURmwqaWI2icQiYRUDn\/i9eHLxNu+22m4wZM0a++OILefrpp6usCNpFZ98G3+R2NTbQIaKC1EmTJhWcETWBAALGhF6I2Ya491z585\/\/LK11Iwmbg86FOeecc+xYzP\/sZ+1VLHj5ZRF9pFQlMdUnOAcBXwKbNonodJFLL\/UtVnamPmI6qeCNkTofpexKS6zg0UcfdebHlHgZxUMmgIAJGbDp1c+YMUN+97vfxWrm+QWz\/nQujL5OIFaDtPH580U6dNCYiL4j6rzzcnE+IQABh0DDhiJvv+1EQ\/\/QURi3EV2JtHLlSvc0kuOQIUMiaYdGSiOAgCmNV+pKmzaB150LI3GTXrNGZNEiET2efHJxD\/Xjtpn2IRARAZ2mpiuMImpOZs6cKV9vW7b0ne98p3LLhSja10fcUbRDG6UTQMCUzixVV7wd1VcoD2oLFiyofHykRS688EI9xB\/0hSlqhc4P+uwzjREgAAGbwBNPiEQ9HWSvvfaSH\/7wh3br+X9RCYvRo0fLJZdckm+YmDEEEDA1d0VmUy3LitR3HQEaN26c06a+SuC4445z4rF+6OOjtm3zJtiP2fInxCCQXQL9+onogryBA6Nn8M9\/\/tNZraQt66qkHXbYQaOhh2uuuUZuuumm0NuhgdIJIGBKZ5aqK3TpYj3dQnObV3retGlT+eabb7alhHt45ZVXZMCAAU4jhXNhnIS4PnRfnAceyLV+550ixxyTi\/MJAdMIPPeciH7p0B3k9Cjh\/bz66qsybNh9kc17qe7J3LlznV14NV2XV+\/kjpJqQoihTZtw954J0fSYqo6uWQRMdKyNbenxxx+Xwln+69evd94NsnTp0kht1gm8kTbo1djUqSLuSBC7AntRIt0EAir+dTLK8uW5+VqHHhqaVb1795azzz47tPprq7hTp06ybt26ymL6ypEoXrj4+99XNknEMAIIGMM6JA5zTjzxRLn55pvtL3L5x0c6EnPmmWeK3iTCtKlwzksr\/RYZZmN1qfvjj+tyFddAIBoCt9ySb2fHHUXefDN33rev2L\/QuaDpuvVtGfsY1a9fv\/LxjcT4M2XKFNm8zY+ePXvKjupbNXuCPL3iCpGzzgqyRuoKkgACJkiaCa5rjz32cG5QlpUXMc8884zoMmvdETMM1xYuXOhsVuXW7c6Fcc9jO150Ub7pbfvT5BOIQcAgAoVztQrNmjw5t3JOR2fWrhXRlw\/pxi0TJojoSxDt33PLskQ3jKtp6\/7CqizLkrVaR2FiTPE+ffpUES1t2rQJ1ZKYd5gI1bc0VI6ASUMvBuiDjrzoHJgNGzY4tap4GT58uP1lLi9snIwAPho2bFhZr95Ejz\/++ABqLbOKBQtEbrklX8mDD+bjxCBQK4GIC9i\/m1VaLJjPViVdTxo3FtH9THSXaVvY6O+6btmvW\/frMmXdD6pZs2bO76RlWdKvXz9pbF+j5fSeoFWYEJo0aVJpxuLFi+URfdVHZUqwkXbtgq2P2oIlgIAJlmcqatM5MHrjcufA6IvN9Eah39aCdFAn4rn13WrKXBO1w755O3a9915+LoyTwAcEDCOgf2Htx7\/y6aciLVvmXkqkf+D1\/7AGfZPixIm1Gr333nvL\/\/7v\/zp7rahg0aBLh4866qhar426gI4MFy6hPv3000Mz4YYbQquaigMggIAJAGIaq9AbWOEcGH0b7KJFi6T6+0GC8l1f6BZUXeXUY914Y\/5yXY2UP0tEDCMzRuDzz0V0j5I99xRZsUKkRQsRXUFoj7DYz4RFxo4VGTRI5KWXxB5SEXt4JRdatHB24J41a5bU9LPCrmvw4MGiL1esKT\/OtMMOO0wKl1B36NBBdIVU0DbZek5U\/wVdL\/UFRwABExzL1NWk33QK58BYliX6zUdvHjpKU47DOhFPR3Qsy3LeOjvdHtbeT5\/Nl1NpwNdatk0BV0l1EIiHgP04yBExrrBZudIZcdEN4iZMmCD6u2dZlq1vcvNiNC3ul7z6gdIl1O+9955TRDfD1BVSzkmAH9deG2BlVBUKAQRMKFjTU6nOgbn\/\/vvl2GOPrXRKlzLqs\/LKhMpI7ZGJ9nC2ZVnOSM748ePtL4lbnYm83bt3F12FFMY3qdqtypc4NMRlqPlWiEHAHAL6nh\/9AqGjrhqmTp0qGjZu3Fi54scca3OW6MhQ\/\/79cyf2Z9irkewm+GcgAQSMgZ1imkmrV6+2R6LHOisWXNv0RmdZlnvqexxkD2FbliX6LUnjeq0GPS+8UDe10xtn4cZ6hflRxAtXQl199dVRNEkbEDCKQOfOnZ3fdx1lresXlbAdOuigg6qsjNJ71Ev6mKzMhnv1ylegg1UvvJA\/J2YegVQJGPPwpscinQPz2WefOSMnrlcqQtx44VG\/zVmW5QxHj7Wfweuoi5ZVcVJYrqb4ZZddJrqhnWVZNWWHmnb55ZdLt27dnDY++OADqaiocOJ8QCCrBPRxsam+69LuN954wzHPsizRVVPOSRkf+mq4wqlvK1aUURmXhk4AARM64vQ0oJtZec2B0UdNlmVJx44dRVc0qGDRcEYdZ8HptZZlyeuvvx4ZwOuvv76yLX1HU+UJEQhklMDy5cvlySefNNJ7XVDwve99L3DbVBNVVARerekVJtI+BEwiuy1eo905MDrEvPPOOzsjLWqRig6dUKc3Fj0vN+heNN8\/\/PByq6nT9dOmTavTdVwEgbQROPnkk411qZj9afTxko6sTJggorsk6D6VuuVU164iLVqIff\/KhTlzxPnRhVmjRztRPgwngIAxvINMNU\/Fir5DadWqVaLxMWPGBG6qbnRnVy7StKnIxo2B119Y4csvvyy6301hGnEIQECkdevW8s4774SLoo61H3PMMaJforraakQ3wrzIVie6p5SuonrbVi16f9IVSwcfnNvD78ILRf74R5FnnhFRwbJypTi3GJ3vYldRacW334ro2xcqE4gYSQABY2S3mG+U7pwb5gZSVQisX5\/b\/lzvOFUygjmZN2+e9O3bV9566y3RuT66uuHXv\/51MJVTCwQSTmDJkiUS4l5xdaajy6j1d1VFyhz73qDbPvzRVif6fjVdWXWwrVpU3NSlgUaNEDB14Rb1NQiYqImnpD39lhOpKzquqxNsn38+sGYrKirs4WNL9t9\/f9GboI4k6c168uTJ8sknnwTWDhUZTwADayEwb17PWkpEm61LvHUlkoqVIFu+++58bV9+KfaobP6cmHkEEDDm9UkiLIpl51wd5\/34Y5FRo+rGyH4Mtf6SSxzRopOOKyoq7OHjraJzego37dKJyrqtugqbujXEVRBIF4F160T+\/W9zfNJXnegXjqAtGjEiX2ODBiKdO4t9vxB+DCWAgDG0Y0w3Szedi8VGFS+nnZZv+s47RfTca8OGiRNFmjcX5y40e7Y0vflmR7TUNmdHdybVJZqRbJAl\/EDAbAL164t8\/\/tm2GhZlrPVQlTWbN4szu1D+DGOAALGuC5JhkEXXHBBfIa6Syd1Rp6+C+amm0T0xSUzZ+ZtGjtWnLuOLo2eMSM3U697dynlRzfx+vnPfy46UlPKdZSFQBoJNGsWv1e6cEDnukRpib7gWwd+7e8+UTbvyaPEAAANHElEQVRLW0UQQMAUASnlRUp2Tzd5Gx33OsOvvxa57TaR3\/xGpH17kTffFNlnHxGdI6PiRfef0UdOU6eKdOhQso\/uBSpejjrqKFsLRb+xnmsDRwiYQGDNGpEpU+KzpG\/fvvKHP\/xBBgwYELkRemvRjX71UVrkjdOgJwEEjCcaMrwIDB8+3CsruvQXXxTp1Gn79vSdTSpets+pc8rRRx\/tPHayLERMnSFyYeIJ6EiErSFi8UNfMzJy5MhQ3jpdrEP6NHqnnXJLsIu9hnLhEohfwITrH7WHQEBHYEKotrQqBw0SmTevtGvKLK2TBi3Lkt\/\/\/vdl1sTlEEgmgbPOEol6hwH9vRsxYoQMHTo0dmg6H8Z+qmx\/oYndFAywCSBgbAj8SyiBAw8UcZc76xab48eH7ojeTK+44grRZZyhN0YDEDCMwH33iei0sijN0leYfKyTUKJs1Ket6dNFjjwy+I07fZr0zMp6BgIm6\/8DSvT\/V7\/6lVx55ZUlXhVS8fffF+nSRUQfzuuE3iFDQmqoarX6ioPu3buLbp5VNYczCKSbQMuWIm3a5H20ByTzJyHE+trPrPSVJSFUXVaVzzxztpx00kll1cHF5RNAwJTPMFM1XHfddfIbnThrkte6TDpie2bPnm0Ppf9axkcw6hOxazQHAV8Cxx0noo9SRHyLlZ2prxI599xzRfd8KbuygCvQfaN69OjBl5iAuZZaHQKmVGKUh8A2Ag8\/\/LCceuqpcvnll29L4QCB9BPQOSCtWoXr59q1a0Xfc6S\/X+G2VPfar7rqKunWrZvoY+W618KV5RBAwJRDL4PX9uxp1pbicXfBli1bnKHkww47LG5TMtc+DsdHYORIEX3hoWuB7lbgxoM4trSfVT399NNBVBVqHSpe6unyrFBboXIvAggYLzKk10hg3LhxNaZnOfHQQw8V3VxLQ5Y54Ht2CNxwg0iTJnl\/e\/cW+ec\/c2\/50HkxbjjlFBGd9Jov6R\/TyfGWZSVqkryKGMtiiwX\/ng0nFwETDtdU1vqPf\/xD9t1331T6VrpTVa\/Qb4zHH3981UTOIJBiAvYTlCre9e8vMmZMbtNr3UNSwwkniAweLNK37zPOZpBdunSRsWPHitfE3EaNGslrr71Wpd4knFxzzTVi0kqpJDALwkYETBAUM1LHWWedlRFPcRMCEKiJwOTJ4rzgUPN0M+633tKYd9A9JXWng8mTj3fminxin5yhifYluh2BTtS1LMsRN7pcetGiRdKnTx87N1n\/1Be+3EXfZwiY6JkH0mIclaxcuTKOZmkTAhAwgEDTpiI9eojo0TXn4IPdWGnHpnYlv\/3tb51HRfoIRs83b94su+22m7Ru3bq0yiidWQIImMx2femOt2jRQiZNmlT6hVwBAQgklsDatWKPkIj92EdC+ylcKr1kyRJ59NFHQ2uLitNDoI4CJj0A8KQ4Aps2bZITTzxRBg0aJBUVFcVdRCkIQCDxBHSbpVmzwnVDvxjpCIzbisnLp10bOcZPAAETfx8Ya8HEiRPtb16559M6se7+++93nmPryw01GGs4hkEAAoEQ6NIlNym3W7dAqvOs5IgjjpBmzZpV5rdr164ynroIDgVGAAETGMp0VKQjLJZlOaMsGtfn0xqGDRsmCxcudJw86qij5LHHHuNZtUODDwikk8Add4g8\/HB0vunutm5rOpn3wQcfdE85QqBGAgiYGrFkLHH+fJF69ZzRlv79+zujLNUfEy1YsEB23333SjCtWrVyNnC7T9\/uVplKBAIQMJxAUebpLeH880UOPbSo4oEUevbZZ51JvW5lw4cPd6McIVAjgXo1ppKYHAJffJG31R45qTy5\/nqxFUkuvPyybPdTUSFOvi1EpG1bkS1bHOEyatQo8frRkRjLyo3OaJk\/\/elPoqsHmjdurKcECEAgJQTOPfeP9v0gWmd69epV5TFSx44dZcqUKdEaQWuJIoCASVR3FWmsPkvW9Y26k5QG3V1KL23ZUhzR8qtfiVRUiHOHWr5c7LuGFPujIqZv377Sr18\/55KhQ4fKGt1T3BY2TgIfEPAjQJ7xBCzLkmeeuSgWO9u0aSNvv\/220\/ann34qR9n3GueEDwjUQAABUwOUxCetXy9iPwqq9GP8eJHXXxf5z39youXaayuz6hJRAfP555\/LrMKlCWvWiOhyhbpUyDUQgIARBPTtz+5ctzgMWvzCC3Lwscfmm+aekmdBbDsCCJjtkCQsYeVKER1F0eBlev36IosXi+y1l1eJktNnzJghe+ljqoceyl27444iKmK0LR31yaWa9ok9EICAB4H58+eLvhKjQ4cOHiUiSN5\/f5F16\/INrVolYouafAIxCOQJIGDyLJIZa9FCROexaHA92GEHsceA3TORE08UOemk\/HlQsXvvzY3o2EPOlVVu3iyiSyCXLatMIgIBCJhN4Oqrr5aDDjpIri1zdDYQL7\/+OjdirJXpvaVwREbTCBDYRgABsw1EJIeoGtGtMz\/4QJz5LnoD+OUvJbSf00\/fXsQsXSqi6TrnJrSGqRgCEAiCwFdffSU632S53yhuEA0VW0c9+8\/S4YfnS48cmY8Tg0ABAft\/SsEZ0eQR0NEO1+rCRzeXXZYTFppWeDNwywZ91MdHhc+rn39e5Lzzgm6F+iAAgYAJ6MTZv\/71rwHXWmZ1uhDBreKuu0R4hYlLI7PHmhxHwNREhbTSCbhzYPTbk4omreG3v9VPkREjRG64IRfnEwIQMIqAriw0yiA1RkeRJ0\/WWC4MGpQ78gmBAgIImAIYRAMgsGWLyC9+ka9o111F7rlHRB9jdemSTycGAQhAwIuAPvo++uh87kXxLOvOG0DMRAIIGBN7Jek23XhjzoM33hCZNy8X1885c0Qef1xjBAhAAAL+BPSR9MyZuTJjxuSOfEKggAACpgAG0YAJPP20SJMm+Ur1W5Wm5VOIQQACRRDIZJFVq\/JLqqdNE5k+PZMYcNqbAALGmw055RIYNUrknXfytejLIPVRUj6FGAQgAIGaCegXnp49xVlNecABIvvtJ\/Ld74qsXi38QEAJIGCUAiEcArqMWl9poLXr7sD6MsgAN9PTaglREKANCMREYMMGkT\/9Kd\/4++8HuiFnvmJiSSSAgEliryXJZl2RpN+YmjbNLetOku3YCgEIxEvgjjtEzjmnqg2FL7CtmsNZxgggYDLW4bG4u9NOZTXLxRCAQEYJHHlk7jUoGXUft\/0JIGD8+ZALAQhAAAJxEdBH0Lvtlm\/9kEPEeedaPoVYhgkgYGrtfApAAAIQgEBsBBYsEGcir07qVQGjm2YKPxAQQcDwvwACEIAABMwloJP\/dS6dBp0TY66lWFadQMjnCJiQAVM9BCAAAQhAAALBE0DABM+UGiEAAQhAIH4CWJByAgiYlHcw7kEAAhCAAATSSAABk8ZexScIQCB+AlgAAQiESgABEypeKocABCAAAQhAIAwCCJgwqFInBOIngAUQgAAEUk0AAZPq7sU5CEAAAhCAQDoJIGDS2a\/xe4UFEIAABCAAgRAJIGBChEvVEIAABCAAAQiEQyCtAiYcWtQKAQhAAAIQgIARBBAwRnQDRkAAAhCAAARMIJAcGxAwyekrLIUABCAAAQhAYBsBBMw2EBwgAAEIQCB+AlgAgWIJIGCKJUU5CEAAAhCAAASMIYCAMaYrMAQCEIifABZAAAJJIYCASUpPYScEIAABCEAAApUEEDCVKIhAIH4CWAABCEAAAsURQMAUx4lSEIAABCAAAQgYRAABY1BnxG8KFkAAAhCAAASSQQABk4x+wkoIQAACEIAABAoIGCVgCuwiCgEIQAACEIAABDwJIGA80ZABAQhAAAIQSASBTBqJgMlkt+M0BCAAAQhAINkEEDDJ7j+shwAEIBA\/ASyAQAwEEDAxQKdJCEAAAhCAAATKI4CAKY8fV0MAAvETwAIIQCCDBBAwGex0XIYABCAAAQgknQACJuk9iP3xE8ACCEAAAhCInAACJnLkNAgBCEAAAhCAQLkEEDDlEoz\/eiyAAAQgAAEIZI4AAiZzXY7DEIAABCAAgeQTKF\/AJJ8BHkAAAhCAAAQgkDACCJiEdRjmQgACEIBAOgjgRXkEEDDl8eNqCEAAAhCAAARiIICAiQE6TUIAAhCInwAWQCDZBBAwye4\/rIcABCAAAQhkkgACJpPdjtMQiJ8AFkAAAhAohwACphx6XAsBCEAAAhCAQCwEEDCxYKfR+AlgAQQgAAEIJJkAAibJvYftEIAABCAAgYwSQMDE1PE0CwEIQAACEIBA3QkgYOrOjishAAEIQAACEIiWQGVrCJhKFEQgAAEIQAACEEgKAQRMUnoKOyEAAQhAIH4CWGAMAQSMMV2BIRCAAAQgAAEIFEsAAVMsKcpBAAIQiJ8AFkAAAtsIIGC2geAAAQhAAAIQgEByCCBgktNXWAqB+AlgAQQgAAFDCCBgDOkIzIAABCAAAQhAoHgCCJjiWVEyfgJYAAEIQAACEHAI\/D8AAAD\/\/xvwvBUAAAAGSURBVAMA\/PFnSwVmvu4AAAAASUVORK5CYII=","height":337,"width":560}}
%---
%[output:564bf27d]
%   data: {"dataType":"text","outputData":{"text":"[07:24:08][INFO]  --- F01 | セクション 3: 正規 SMILES  [Foundation L1] ---\n","truncated":false}}
%---
%[output:83264299]
%   data: {"dataType":"text","outputData":{"text":"[07:24:08][INFO]    入力: OCC       ->  正規形: CCO\n[07:24:08][INFO]    入力: CCO       ->  正規形: CCO\n[07:24:08][INFO]    入力: C(O)C     ->  正規形: CCO\n","truncated":false}}
%---
%[output:7c82df25]
%   data: {"dataType":"text","outputData":{"text":"[07:24:08][INFO]  検算 2: 3 つの表記は同じ正規 SMILES（CCO）になる\n","truncated":false}}
%---
%[output:884f6e7d]
%   data: {"dataType":"text","outputData":{"text":"[07:24:08][INFO]    Kekule 表記 C1=CC=CC=C1 の正規形: c1ccccc1（芳香族の小文字表記に直る）\n","truncated":false}}
%---
%[output:318b72ad]
%   data: {"dataType":"text","outputData":{"text":"[07:24:08][INFO]  --- F01 | セクション 4: ファイルの往復  [Foundation L1] ---\n","truncated":false}}
%---
%[output:3ef50756]
%   data: {"dataType":"text","outputData":{"text":"[07:24:09][WARN]  readSmilesList: line 6, SMILES 'INVALID_SMILES' skipped (Invalid SMILES: RDKit could not parse 'INVALID_SMILES'.)\n[07:24:09][INFO]  readSmilesList: loaded 4 molecules from 'result\\runs\\20261223_072406\\sample_molecules.smi' (1 skipped)\n","truncated":false}}
%---
%[output:12598af3]
%   data: {"dataType":"text","outputData":{"text":"[07:24:09][INFO]  SMILES リストから 4 分子を読み込んだ（ファイルの有効行は 4、不正行は 1）\n","truncated":false}}
%---
%[output:7815a9a6]
%   data: {"dataType":"text","outputData":{"text":"[07:24:09][INFO]  writeSdf: wrote 4 molecules to 'result\\runs\\20261223_072406\\sample_output.sdf'\n","truncated":false}}
%---
%[output:94faf18a]
%   data: {"dataType":"text","outputData":{"text":"[07:24:09][INFO]  readSdf: loaded 4 molecules from 'result\\runs\\20261223_072406\\sample_output.sdf' (0 skipped)\n","truncated":false}}
%---
%[output:2c38da12]
%   data: {"dataType":"text","outputData":{"text":"[07:24:09][INFO]  検算 3: SDF の往復で 4 分子の正規 SMILES がすべて一致\n","truncated":false}}
%---
%[output:3f41b6d1]
%   data: {"dataType":"text","outputData":{"text":"[07:24:09][INFO]  --- F01 | セクション 5: 付属データセット  [Foundation L1] ---\n","truncated":false}}
%---
%[output:905295c3]
%   data: {"dataType":"text","outputData":{"text":"[07:24:11][INFO]  日用化学品 DB: 30 件、不正な SMILES は 0 件\n","truncated":false}}
%---
%[output:16c20df5]
%   data: {"dataType":"text","outputData":{"text":"[07:24:14][INFO]  検算 4: 分子式が表と一致 30 \/ 30、分子量が一致（差 0.05 未満）30 \/ 30\n","truncated":false}}
%---
%[output:6938af76]
%   data: {"dataType":"text","outputData":{"text":"[07:24:15][INFO]  writeSdf: wrote 30 molecules to 'result\\runs\\20261223_072406\\everyday_chemicals.sdf'\n","truncated":false}}
%---
%[output:15fb1eb9]
%   data: {"dataType":"text","outputData":{"text":"[07:24:15][INFO]  readSdf: loaded 30 molecules from 'result\\runs\\20261223_072406\\everyday_chemicals.sdf' (0 skipped)\n","truncated":false}}
%---
%[output:9b37dd31]
%   data: {"dataType":"text","outputData":{"text":"[07:24:15][INFO]  SDF に保存して読み戻した件数: 30 \/ 30\n","truncated":false}}
%---
%[output:69b2f3b4]
%   data: {"dataType":"text","outputData":{"text":"[07:24:15][INFO]  --- F01 | セクション 6: まとめ  [Foundation L1] ---\n","truncated":false}}
%---
%[output:1914f622]
%   data: {"dataType":"text","outputData":{"text":"[07:24:15][INFO]  1. 不正な SMILES は例外にならず None になる。emk.mol.isValid で必ず確かめる。\n","truncated":false}}
%---
%[output:2573220a]
%   data: {"dataType":"text","outputData":{"text":"[07:24:15][INFO]  2. 同じ分子は、正規 SMILES にすれば同じ文字列になる。重複検出や往復検算に使う。\n","truncated":false}}
%---
%[output:547f6d8c]
%   data: {"dataType":"text","outputData":{"text":"[07:24:15][INFO]  3. ファイルに書いて読み戻したら、正規 SMILES で元と同じか確かめる。\n","truncated":false}}
%---
%[output:397b0e1d]
%   data: {"dataType":"text","outputData":{"text":"[07:24:15][INFO]  4. 表の値と構造から計算した値を突き合わせると、データの誤りが見つかる。\n","truncated":false}}
%---
%[output:374275e1]
%   data: {"dataType":"text","outputData":{"text":"[07:24:15][INFO]  出力ファイルは: result\\runs\\20261223_072406\n","truncated":false}}
%---
