%[text] # F03: 分子を 0 と 1 の列にする -- フィンガープリント
%[text] **化学での問い:** 100 万種の化合物から、似た構造の分子を探したい。構造どうしを 1 組ずつ照合すると時間がかかりすぎる。構造の特徴を、計算機が一瞬で比べられる形にできないか。
%[text] **計算機での表現:** フィンガープリント（指紋）: 構造の特徴を、固定の長さの 0 と 1 の列（ビット列）にしたもの。「その特徴がある = 1、ない = 0」。2 つのビット列の比較は、ビット演算だけで済む。代償は、元の構造に戻せないこと。違う分子が同じビットを立てる「衝突」が起きる。
%[text] **検算の考え方:** ビット数や ON の数を覚えるのではなく、成り立つべき性質を確かめる。同じ分子は表記が違っても同じ指紋になる。半径を広げると特徴は減らない。折り畳みの衝突は数えられる。MACCS は 0 番が使われない。
%[text] **前提:** F01 完了。追加ツールボックス不要（MATLAB 単独で実行できる）
%[text] **使う素の RDKit 呼び出し:** docs/cookbook.md の §3（Morgan）・§4（MACCS）・§5（類似度）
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
logSection("F03", "セクション 0: セットアップ", "Foundation L1"); %[output:693355be]
emk.setup.initPython(); %[output:568dd78a]
logInfo("F03: セットアップ完了"); %[output:2425b5e5]
%%
%[text] ## セクション 1: Morgan 指紋 -- 構造の周りの環境をビットにする
logSection("F03", "セクション 1: Morgan 指紋", "Foundation L1"); %[output:64e670fd]
%[text] **化学での意味:** 各原子について、結合を何本か先までたどった「周りの環境」を特徴と見なす。
%[text] **計算機での表現:** 環境ごとに数（ハッシュ値。文字列や構造から機械的に計算した整数で、同じ入力からは必ず同じ値になる）を決め、ビット列の位置に写して 1 を立てる。既定は半径 2、長さ 2048。半径 2 の Morgan 指紋は直径 4 に相当するので ECFP4 と呼ぶ。素の RDKit では radius と fpSize を int32 と pyargs で渡す（cookbook §3）。`emk.fingerprint.morgan` は、その型の罠を包んだ関数である。
%[text] **検算:** (1) 同じ分子の別表記は同じ指紋になる。(2) 自分自身との Tanimoto 類似度は 1。(3) 違う分子は違う指紋。Tanimoto 類似度は「両方で立っているビット数 / どちらかで立っているビット数」で、0（共通なし）から 1（完全一致）をとる。使い方は F04 で詳しく扱う。
names = ["ethanol", "aspirin", "caffeine"];
smiles = ["CCO", "CC(=O)Oc1ccccc1C(=O)O", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"];
nMol = numel(names);
mols = cell(1, nMol);
fps = cell(1, nMol);
for i = 1:nMol
    mols{i} = emk.mol.fromSmiles(smiles(i));
    fps{i} = emk.fingerprint.morgan(mols{i});
end
fpAlt = emk.fingerprint.morgan(emk.mol.fromSmiles("OCC"));   % エタノールの別表記
sameFp = isequal(emk.fingerprint.toArray(fpAlt), emk.fingerprint.toArray(fps{1}));
if ~sameFp
    error("f03:altSmiles", "同じ分子の別表記で指紋が違う");
end
selfSim = double(py.rdkit.DataStructs.TanimotoSimilarity(fps{2}, fps{2}));
if selfSim ~= 1
    error("f03:selfSim", "自分自身との類似度が 1 ではない");
end
diffFp = ~isequal(emk.fingerprint.toArray(fps{2}), emk.fingerprint.toArray(fps{3}));
if ~diffFp
    error("f03:diffMol", "違う分子なのに指紋が同じ");
end
logInfo("検算 1: 別表記（OCC と CCO）で指紋が一致、自己類似度 %.1f、アスピリンとカフェインは別の指紋", selfSim); %[output:64c8df44]
%%
%[text] ## セクション 2: 半径と ON ビット数 -- 衝突を数える
logSection("F03", "セクション 2: 半径と衝突", "Foundation L1"); %[output:042e4fd3]
%[text] 半径を広げると、より遠くの環境まで特徴になるので、特徴の種類は減らない。
%[text] ところが、ビット列は長さが決まっているので、違う特徴が同じ位置に重なる（衝突）。
%[text] 折り畳む前の特徴の数（疎な指紋）と、折り畳んだ後の ON ビット数の差が、衝突の数である。
%[text] **検算:** 折り畳む前の数は半径とともに減らない。ON ビット数は折り畳む前の数を超えない。emk の指紋の ON ビット数は、素の RDKit の指紋と同じ。
radii = 0:3;
nR = numel(radii);
nUnfolded = zeros(nMol, nR);
nFolded = zeros(nMol, nR);
nRaw = zeros(nMol, nR);
for i = 1:nMol
    for r = 1:nR
        gen = py.rdkit.Chem.rdFingerprintGenerator.GetMorganGenerator( ...
            pyargs("radius", int32(radii(r)), "fpSize", int32(2048)));
        nUnfolded(i, r) = double(py.len(gen.GetSparseCountFingerprint(mols{i}).GetNonzeroElements()));
        nRaw(i, r) = double(gen.GetFingerprint(mols{i}).GetNumOnBits());
        nFolded(i, r) = sum(emk.fingerprint.toArray(emk.fingerprint.morgan(mols{i}, Radius=radii(r))));
    end
end
if any(diff(nUnfolded, 1, 2) < 0, "all")
    error("f03:radiusMonotone", "半径を広げたのに特徴の種類が減った");
end
if any(nFolded > nUnfolded, "all")
    error("f03:foldedBound", "ON ビット数が折り畳む前の数を超えた");
end
if ~isequal(nFolded, nRaw)
    error("f03:wrapperMatch", "emk の指紋と素の RDKit の指紋で ON ビット数が違う");
end
col = find(radii == 2);
tblR2 = table(names', nUnfolded(:, col), nFolded(:, col), nUnfolded(:, col) - nFolded(:, col), ...
    VariableNames=["Name", "Unfolded", "OnBits", "Collisions"]);
disp(tblR2); %[output:16486e71]
logInfo("検算 2: 半径 0 から 3 で、折り畳む前の数は減らず、ON ビット数はそれ以下"); %[output:8c5907d5]
logInfo("アスピリンの ON ビット数（半径 0 から 3）: %s", mat2str(nFolded(2, :))); %[output:71afb82f]
logInfo("アスピリンの折り畳む前の数（半径 0 から 3）: %s", mat2str(nUnfolded(2, :))); %[output:428cde04]
%[text] 長さを短くすると、衝突は増える（アスピリン、半径 2）。
sizes = [2048 512 128 32];
collisions = zeros(1, numel(sizes));
for k = 1:numel(sizes)
    onK = sum(emk.fingerprint.toArray(emk.fingerprint.morgan(mols{2}, Radius=2, NBits=sizes(k))));
    collisions(k) = nUnfolded(2, col) - onK;
end
if any(diff(collisions) < 0)
    error("f03:collisionTrend", "長さを短くしたのに衝突が減った");
end
logInfo("検算 3: 長さ %s の衝突数は %s（短いほど増える）", mat2str(sizes), mat2str(collisions)); %[output:35b6dd06]
%[text] **読み方:** 指紋は「似ているか」の目安であり、同一性の証明には使えない。
%%
%[text] ## セクション 3: MACCS キー -- 人が決めた 166 個の特徴
logSection("F03", "セクション 3: MACCS キー", "Foundation L1"); %[output:6b401355]
%[text] **化学での意味:** 官能基や環の大きさなど、人が決めた構造キーが、分子にあるかどうか。
%[text] **計算機での表現:** 長さ 167 のビット列。0 番は使われず、実質 166 個のキー（資料によって 166 とも 167 とも書かれる）。emk の関数は使わず、素の RDKit を呼ぶ（cookbook §4）。
%[text] **検算:** 長さは 167、0 番はどの分子でも OFF、ON ビット数は 166 以下。
maccsArr = cell(1, nMol);
maccsOn = zeros(1, nMol);
maccsLen = zeros(1, nMol);
maccsBit0 = false(1, nMol);
for i = 1:nMol
    fm = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mols{i});
    maccsArr{i} = emk.fingerprint.toArray(fm);
    maccsOn(i) = double(fm.GetNumOnBits());
    maccsLen(i) = double(fm.GetNumBits());
    maccsBit0(i) = maccsArr{i}(1);
end
if any(maccsLen ~= 167) || any(maccsBit0) || any(maccsOn > 166)
    error("f03:maccsCheck", "MACCS の長さまたは 0 番ビットが想定と違う");
end
if ~isequal(cellfun(@sum, maccsArr), maccsOn)
    error("f03:maccsSum", "toArray の ON ビット数が RDKit の値と違う");
end
logInfo("検算 4: MACCS の長さは %d、0 番は全分子で OFF、ON ビット数は %s", maccsLen(1), mat2str(maccsOn)); %[output:6ad6c27c]
%%
%[text] ## セクション 4: MATLAB の配列にする
logSection("F03", "セクション 4: toArray", "Foundation L1"); %[output:3eeed6ef]
%[text] `emk.fingerprint.toArray` は、指紋を logical の行ベクトルにする。機械学習の特徴量や自分の計算に使う。
%[text] **検算:** 型は logical、形は 1 x 長さ、ON の位置が RDKit の GetOnBits と一致する。RDKit のビット番号は 0 から、MATLAB の添字は 1 から数える。
arrAsp = emk.fingerprint.toArray(fps{2});
if ~islogical(arrAsp) || ~isequal(size(arrAsp), [1 2048])
    error("f03:arrayShape", "toArray の型または形が想定と違う");
end
onBits = cellfun(@double, cell(py.list(fps{2}.GetOnBits())));
if ~isequal(find(arrAsp) - 1, onBits)
    error("f03:onBitsMatch", "ON ビットの位置が RDKit と一致しない");
end
logInfo("検算 5: toArray は logical の 1 x %d で、ON ビット %d 個の位置が RDKit と一致", numel(arrAsp), numel(onBits)); %[output:4601fc9c]
%%
%[text] ## セクション 5: ビットパターンを見る
logSection("F03", "セクション 5: ビットパターン", "Foundation L1"); %[output:755cd900]
figure("Name", "F03 Morgan bits"); %[output:048766ad]
for i = 1:nMol %[output:group:7e181d98]
    bits = emk.fingerprint.toArray(fps{i});
    subplot(nMol, 1, i); %[output:048766ad]
    stem(find(bits), ones(1, sum(bits)), "Marker", "none", "LineWidth", 1);
    xlim([1, 2048]);
    ylim([0, 1.5]);
    ylabel(names(i));
    set(gca, "YTick", []);
    if i == 1
        title("Morgan（ECFP4、2048 ビット）");
    end
    if i == nMol
        xlabel("ビットの位置");
    end
end %[output:group:7e181d98]
figure("Name", "F03 MACCS bits"); %[output:9574e0d7]
imagesc(cell2mat(maccsArr(:))); %[output:9574e0d7]
colormap([1 1 1; 0 0.45 0.74]); %[output:9574e0d7]
yticks(1:nMol); %[output:9574e0d7]
yticklabels(names); %[output:9574e0d7]
xlabel("MACCS キーの位置（1 から 167）"); %[output:9574e0d7]
title("MACCS キー"); %[output:9574e0d7]
density = [nFolded(:, col)' / 2048; maccsOn / 166];
logInfo("ON の割合: Morgan %s、MACCS %s", mat2str(round(density(1, :), 3)), mat2str(round(density(2, :), 3))); %[output:87f160f2]
%[text] **使い分け:** 類似度検索や機械学習には、細かく区別できる Morgan を使う。どの官能基があるかを人が読みたいときは、意味が決まっている MACCS を使う。
%%
%[text] ## セクション 6: まとめ
logSection("F03", "セクション 6: まとめ", "Foundation L1"); %[output:26c7d7e6]
logInfo("1. 指紋は、構造の特徴を固定長の 0 と 1 の列にしたもの。同じ分子は表記が違っても同じ指紋になる。"); %[output:6d3e3bca]
logInfo("2. 折り畳みで衝突が起き、ON ビット数は元の特徴の数より少なくなりうる。衝突は数えられる。"); %[output:21a39fd6]
logInfo("3. 指紋は似ているかの目安で、同一性の証明ではない。短くするほど衝突は増える。"); %[output:835fb7b0]
logInfo("4. MACCS は長さ 167 で 0 番は使われない。数は資料によって違うので、自分で確かめる。"); %[output:1405c983]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:693355be]
%   data: {"dataType":"text","outputData":{"text":"[07:24:45][INFO]  --- F03 | セクション 0: セットアップ  [Foundation L1] ---\n","truncated":false}}
%---
%[output:568dd78a]
%   data: {"dataType":"text","outputData":{"text":"[07:24:45][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:2425b5e5]
%   data: {"dataType":"text","outputData":{"text":"[07:24:45][INFO]  F03: セットアップ完了\n","truncated":false}}
%---
%[output:64e670fd]
%   data: {"dataType":"text","outputData":{"text":"[07:24:45][INFO]  --- F03 | セクション 1: Morgan 指紋  [Foundation L1] ---\n","truncated":false}}
%---
%[output:64c8df44]
%   data: {"dataType":"text","outputData":{"text":"[07:24:46][INFO]  検算 1: 別表記（OCC と CCO）で指紋が一致、自己類似度 1.0、アスピリンとカフェインは別の指紋\n","truncated":false}}
%---
%[output:042e4fd3]
%   data: {"dataType":"text","outputData":{"text":"[07:24:46][INFO]  --- F03 | セクション 2: 半径と衝突  [Foundation L1] ---\n","truncated":false}}
%---
%[output:16486e71]
%   data: {"dataType":"text","outputData":{"text":"       Name       Unfolded    OnBits    Collisions\n    __________    ________    ______    __________\n\n    \"ethanol\"         6          6          0     \n    \"aspirin\"        25         24          1     \n    \"caffeine\"       25         25          0     \n\n","truncated":false}}
%---
%[output:8c5907d5]
%   data: {"dataType":"text","outputData":{"text":"[07:24:49][INFO]  検算 2: 半径 0 から 3 で、折り畳む前の数は減らず、ON ビット数はそれ以下\n","truncated":false}}
%---
%[output:71afb82f]
%   data: {"dataType":"text","outputData":{"text":"[07:24:49][INFO]  アスピリンの ON ビット数（半径 0 から 3）: [6 16 24 31]\n","truncated":false}}
%---
%[output:428cde04]
%   data: {"dataType":"text","outputData":{"text":"[07:24:49][INFO]  アスピリンの折り畳む前の数（半径 0 から 3）: [7 17 25 32]\n","truncated":false}}
%---
%[output:35b6dd06]
%   data: {"dataType":"text","outputData":{"text":"[07:24:49][INFO]  検算 3: 長さ [2048 512 128 32] の衝突数は [1 1 2 6]（短いほど増える）\n","truncated":false}}
%---
%[output:6b401355]
%   data: {"dataType":"text","outputData":{"text":"[07:24:49][INFO]  --- F03 | セクション 3: MACCS キー  [Foundation L1] ---\n","truncated":false}}
%---
%[output:6ad6c27c]
%   data: {"dataType":"text","outputData":{"text":"[07:24:49][INFO]  検算 4: MACCS の長さは 167、0 番は全分子で OFF、ON ビット数は [9 21 46]\n","truncated":false}}
%---
%[output:3eeed6ef]
%   data: {"dataType":"text","outputData":{"text":"[07:24:49][INFO]  --- F03 | セクション 4: toArray  [Foundation L1] ---\n","truncated":false}}
%---
%[output:4601fc9c]
%   data: {"dataType":"text","outputData":{"text":"[07:24:50][INFO]  検算 5: toArray は logical の 1 x 2048 で、ON ビット 24 個の位置が RDKit と一致\n","truncated":false}}
%---
%[output:755cd900]
%   data: {"dataType":"text","outputData":{"text":"[07:24:50][INFO]  --- F03 | セクション 5: ビットパターン  [Foundation L1] ---\n","truncated":false}}
%---
%[output:048766ad]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeybsYst23Wni44cDAoUd9R\/gbPuqENnEo4M72IEmkDBKLggcxEyTDJYgaeD4QbixZ6gn8aZZ1BgJUqEzEUMwiiQA9MG0xeEkMSLHs5m7tf3rvd2161Tp+qcqtp71\/6Mf3fttfauvdb+dnWfpdPSxf\/z\/yQgAQlIQAISkEBlBC46\/08CEpCABCQggZkEXJ6bgA1M7hswvwQkIAEJSEACswnYwMxG5gMSkIAE8hOwAgm0TsAGpvU3wPNLQAISkIAEKiRgA1PhpVmyBPITsAIJSEACeQnYwOTlb3YJSEACEpCABE4gYANzAjQfyU\/ACiQgAQlIoG0CNjBt37+nl4AEJCABCVRJwAbmpGvzIQlIQAISkIAEchKwgclJ39wSkIAEJCCBlggseFYbmAVhupUEJCABCUhAAtsQsIHZhrNZJCABCUggPwEr2BEBG5gdXaZHkYAEJCABCbRCwAamlZv2nBKQQH4CViABCSxGwAZmMZRuJAEJSEACEpDAVgRsYLYibR4J5CdgBRKQgAR2Q8AGZjdX6UEkIAEJSEAC7RCwgWnnrvOf1AokIAEJSEACCxGwgVkIpNtIQAISkIAEJLAdgZYamO2omkkCEpCABCQggVUJ2MCsitfNJSABCUhAArUTKLN+G5gy78WqGiBwdXU1eMpD8cHFCwb7efH7inRT46zjGWxfxPtiTT92yGct6s8TC\/Xn8JnDhvBR+H3bn8NH\/XVD\/rF1x+aH9jQmAQm8J2AD856D\/0ogC4H+B1jf36oo8j48PHyUjlgqFsTaNE6MOZTGGRNDjFOlzzDf94kdEmtjL8axjnHEsfgxhx3yWYf6c6zvK9aw\/tBcPz7ms0\/sObau9TnPL4EhAjYwQ1SMSaAQAny4haIkfMapZRxiDh3yiTNfkqiJD\/M1azonB88iakRpncTn+OlaxxKQwOkEbGBOZ+eTEjibAB+G8QGIxY9NwyeG8Ptz4YdlHWPWMkaMiSF8lMaIHxLrUh1ax54xd2h9Gmccz6Tj2OOYjWePrYv5QznYhznEONY\/t13HHOrHp\/g8x\/5oynrXSEAC0wjYwEzj5CoJFEWAD8W0IHwUMcZ8YKKInWLZJ9WhPdI8h9anccbpXjyPiIVlfEys7e916BnWIuZTy\/MoYsyfIvY49Bxz6Nwch\/Y3LoEWCdjAtHjrnrkoAvHBhh0qbEqMD0YUaxmzH4pYqZYaQ9TIGHtMccZj65hnz1D42CXEvlP3mbN26p6uk0CrBGxgWr15z108AT7s+JAO4R8qmjnEWtbEOHxiY4r1\/TU8n4r5WJvGiTG3pNj\/2H6sQbGOOvBD+DE3ZJmfunbo+X6MvdizHz\/kz11\/aB\/jEmiRgA1Mi7c+68wuXotA+kE3NmYORR3pmBg+H4SIMTHEOBQ+FhHHpiLGHhHD7+vQXBqPcWrZJ\/UPjdN1jNN6+s8wH0rnIoZN4zHux\/FRzPctc9SRqr8m5ljbnzvk88yc9Yf2MS6BVgnYwLR68557VwT4IETnHmqJPc6tIX2+lHqoI1VaI+OYY5yKeOqn47G5dJ1jCUhgmEDxDcxw2UYlIAEJSEACEmiZgA1My7fv2SUgAQlIYK8Edn8uG5jdX7EHlIAEJCABCeyPgA3MhDt9fHzslAx8B3wHfAdmvAP+3izmc2PCx1yVS2xgjlwbv7BevXrV3d7eKhn4DvgO+A74DlT3DnzyySdPzdSRj7vqpm1gjlwZDcybN2+6u7u77v7+vli9fPny6STWucwd1cKTd7KWWjeu86yf1VpqraVO39Nlfi\/BMTT17lnHZ9jTB8TO\/rGBmXih19fX3c3NTbGiPo6Ctc7z7wmONfDkrmuptZY6ZXr+zw8M+6rl\/vdWZ5yH32d7kw3M3m7U85RBwCokIAEJSGBVAjYwq+LdbvPLy8uOrwqx22Wdn4n6rHM+t7EnZDpG57Q5mZ7GbewpmY7RmT9XC8\/5J5v+hA3MdFZFr4yX+UORxRrrXP5qZCrT5Qksv6Pv6bJMa+G57Kmf72YD85yHngQkIAEJSEACFRBYp4Gp4OCWKAEJSEACEpBAvQRsYOq9OyuXgAQkIIGdEfA40wnYwExn5UoJSEACEpCABAohYANTyEVYhgQkIIH8BKxAAvUQsIGp566sVAISkIAEJCCBDwRsYD6A0EhAAvkJWIEEJCCBqQRsYKaScp0EJCABCUhAAsUQaLKBubq66g6pmJuxkAwETCkBCUhAArUQaLKBeXh46A6plouzTglIQAISkEDLBJpsYNILT7+JSeM5xuaUgAQkIAEJSGAagaYbGJqX9JsY\/GnYXCUBCUhAAhKQQE4CSQOTswxzS0ACEpCABCQggekEbGCms3KlBCQgAQlI4GMCRrIQaLqB4c9H\/NkohJ\/lFkwqAQlIQAISkMAsAk03MJCiaQnhr6Fv\/OhX3Xc\/+80aW4\/uSU5yjy46MPnZL3\/bff17Pzswa7hEAufcd4nnoaY9nolzLayn7fhZh9eT4z8SaIBA8w1MA3fsESUgAQlIQAK7I9B8AxN\/Pgq7uxv2QBJYm4D7S0ACEshAoOkGhqYl\/nwUNsMdmFICEpCABCQggZkEmm5gZrJyeZkErEoCEpCABBok0HwDw7cwqRp8BzyyBCQgAQlIoDoCTTcw8Wej1M6+QR+QgAQkIAEJSGBzAk03MNBOv31hTExJQAISkIAEJLAugXN3b7qBoWHh2xcghmWsJCABCUhAAhIom0DTDUzZV2N1EpCABCSwHgF3rp1A0w0M37rEtzBha79Q65eABCQgAQm0QKDpBoYLpolJLWMlAQlIYG0C7i8BCZxHoPkG5jx8Pi0BCUhAAhKQQA4CzTcw\/OkoVY5LMKcEtidgRglIQAJ1E2i6gaFx4U9Iqeq+TquXgAQkIAEJtEGg6QamjSsu85RWJQEJSEACEjiHQJMNDN+8IMBhUxFTEpCABCQgAQmUTaDJBubh4aFL\/2yUjsu+LquTgAQkIAEJSAACTTYwHBzxzQs21PcjrpWABCQgAQlIoOu6giA02cDQqCDuARvimxhiSgISkIAEJCCBsgk02cDQqCCuBhvCVxKQgAQkUCwBC5PAlwSabGDi9DQuMdZKQAISkIAEJFAPgaYbmHquyUolIIEiCFiEBCRQDIHmG5j4779wI4yxSgISkIAEJCCBsgk03cDQsPhnpLJfUKt7RkBHAhKQgAQ+EGi6gfnAQCMBCUhAAhKQQGUEmm5g+PaFb2G4Myw+Y3WAgGEJSEACEpBAIQSabmC4A5qWEL6SgAQkIAEJSKB8AjU1MOXTtEIJSEACEpCABDYhYAOzCWaTSEACEpCABHIR2GdeG5h93qunkoAEJCABCeyagA3Mrq\/Xw0lAAhLIT8AKJLAGARuYNai6pwQkIAEJSEACqxKwgVkVr5tLQAL5CViBBCSwRwI2MHu8Vc8kAQlIQAIS2DkBG5idX7DHy0\/ACiQgAQlIYHkCNjDLM3VHCUhAAhKQgARWJmADszLgrbZ\/fHzsXr9+3WGf5yzLoz7rXPZOvmL6dtmNF97tqzofF955+e1qqbWWOrmhWmq1Tm6rDtnA1HFPR6uMH7qjCzMvsM7lL0CmMl2ewPI7+p4uy7QWnsue+vluqzcwz9PpSUACEpCABCQggfMJ2MBMZEi3e6ouvvjDuz\/tvH2nx9UUx0hrJO\/bt6flvPji9x1K91tiPFTnEvsuvUctdXLuqJX7OvW+2WdtRZ1z8ly8+9nJcaZTap1zrqXWpnXC6vFx3d8zj+\/+VH2q0lpP3WOL5wqqc\/TzYmqdsW6P1gbmyK1eXl5219fX3YsXL7rb29uT9OtPv9OhU5+f8hz1cRRsrP\/JD7\/Vff7jlyfV\/INvf7P72k+\/f9KzkX\/IUl+\/zqF1uWO11AmnqPWf\/+6vT75v9llbUSd2aq5z3uGpOYbWUWNt7ym\/Y9DQeUqI1ci0BG6HapjKk3V8hvFZxju9J13s6TBrnIVLv7u76+7v75UMfAd8B9p5B7zr3dw1n2FrfD7m3tMGZsIN0MTc3Nx0Sga+A74DvgO+A7W9A3yGTfioq26JDUx1V2bBEmiCgIeUgAQkMErABmYUj5MSkIAEJCABCZRIwAamxFs5UtPV1VWH0mX4oYiHj41YLpvWwDgU9YSPjdiWlryhp7zv\/gkf+859+n\/GoafAxv8M5Y4YNsphHIrYFpac\/TzEQjEXPnYsFnNL2zRv7E0MhY\/FD+Gj8LH4a2ssTzrHOBQ1hY+N2Fp2KAexUOQNHzsWi7mlbZo39iaGwsfih\/BR+Fj8tUUelObBD0U8fOxYLOb2Ym1gKrtJXtCHh4cOMaZ8LH4IH4WPxWdtDqW5GVNPCB+Fj8Xfsk7ykTdE7n4MH8UaLD5rtxL5yIsYkxeLH8JH4WPxWbu2hvIQo4YQPgofi48Yh\/DXqndob2L93GmMOXzEOIS\/Vp3sO7Z\/Osc4asLiI8YhfPZcQ0N7E4vcWPL2Y\/iI+RA+a9fQ0N7E+rnTGHP4iHEIf40aY0\/27+dKY8zhI8YhfBQ+Fj\/23ZO1gSnzNndTFT84\/ACVfiDqRKXXWXJ9Ndwz\/Gqpc6xW3tWSznGoFupEnKUEHaqzhNqsYT4BG5j5zLI+UdMPIL+4aqmXOhE1Z73gkeRRHzUyHlnq1EwCNfGs6f7hiqh55pVstjzqo0bGmyU+kqikWo6Umm16uIHJVo6JpxIo7YftUN3UiZgPy1jNJwA\/fqkhxvN38IljBOAK32Prcs9TJ6KOsIzVfALw484R4\/k7rPsENVHbulnq3N0GpsJ7q+WF5ocuBGbGWCWBEgn4c1XirdRX05IV1\/JOLnnmOXvZwMyhVdBaXmxESTQGjEP4KHwsPmtzizqoJ4SPwsfib1kn+ciLGJMbix\/CR+Fj8Vm7lchHXsSYvFj8ED4KH4vP2hwiNzWE8FH4WHzEOISfo97IT25qCB+LjxiH8FmbW9QRNWHxEeMQ\/pZ1kq+fO40xh48Yh\/Ct8ysCwYUIbMLH4iPGIXwUPhaf5\/cmG5gKb5SXMRTlh48di8Xc1vZYXcyHtq6NfEO5I4ZlDWIcwt9aQ7kjho16GIcitoUlZz8PsVDMhY8di8Xc0jbNG3sTC82Nxfo1LDUd2jedY\/zw8P5\/oRjrh2Ixt7QlV39PYiiN44ciHj42YmvZoRzEUJoTPxTx8LERW9OSJxR5wsfOjcX6vVgbmL3cpOeQgAQkIAEJNETABqahy\/aoElibgPtLQAIS2IqADcxWpM0jAQlIQAISkMBiBGxgFkPpRvkJWIEEJCABCbRCwAamlZv2nBKQgAQkIIEdEbCBWfAy3UoCEpCABCQggW0I2MBsw9ksEpCABCQgAQkMEzgpagNzEjYfkoAEJCABCUggJwEbmJz0zS0BCUhAAvkJWEGVBGxgqrw2i5aABCQgAQm0TcAGpu379\/QSkEB+AlYgAQmcQMAG5gRoPiIBCUhAAhKQQF4CNjB5+ZtdAvkJWIEEJCCBCgnYwFR4aZYsGQqmvgAAEABJREFUAQlIQAISaJ2ADUzrb0D+81uBBCQgAQlIYDYBG5jZyHxAAhKQgAQkIIHcBGxgct+A+SUgAQlIQAISmE3ABmY2Mh+QgAQkIAEJSCA3ARuY3DdgfglIQAISkIAEZhOwgZmNzAckIAEJSCA\/AStonYANTOtvgOeXgAQkIAEJVEjABqbCS7NkCUggPwErkIAE8hKwgcnL3+wSkIAEJCABCZxAwAbmBGg+IoH8BKxAAhKQQNsEbGDavn9PLwEJSEACEqiSgA3MhGt7fHzs1HMG8pCH74DvgO9AHe\/AhI+5KpfYwBy5Nn5AX7161d3e3ioZ+A74DvgO+A5U9w588sknT\/8h\/MjHXXXTlTYw23GmgXnz5k13d3fX3d\/fF6uXL18+QbHOZe6oFp68k7XUWkudMl3mZwiOqWq5\/73VyXn4DHv6gNjZPzYwEy\/0+vq6u7m5KVbUx1Gw1nn+PcGxBp7cdS211lKnTM\/\/+YFhX7Xc\/97qjPPw++xJO\/rHBmZHl+lRJCABCUhAAq0QsIHZyU1fXl52fFWILflI1Gedy96QTJflyW4yhcKy+sC0wy6787K7UZ+\/o5ZlutZuNjBrkd143\/ih2zjt7HTWORvZ0QdkehTR7AUynY3s6AMyPYpo1oJaeM461MzFNjAzgblcAhKomIClS0ACuyFgA7Obq\/QgEpCABCQggXYI2MC0c9eeND8BK5CABCQggYUI2MAsBNJtJCABCUhAAhLYjoANzHas82eyAglIQAISkMBOCNjA7OQiPYYEJCABCUigJQJbNjAtcfWsEpCABCQgAQmsSMAGZkW4bi0BCUhAAhI4n4A7DBGwgRmiYkwCEpCABCQggaIJ2MAUfT0WJwEJSCA\/ASuQQIkEbGBKvBVrkoAEJCABCUhglIANzCgeJyUggfwErEACEpDAxwSab2Curq66VB8jMiIBCUhAAhKQQGkEmm5gaFweHh66VKVdkPXkJ2AFEpCABCRQHoGmG5jyrsOKJCABCUhAAhKYQqD5BoZvYVJNgbbtmn1k+\/m\/ft59\/Xs\/6\/79j\/8x+0A899kvfzv7uS0f+NO\/+afub\/\/x30ZTcgbOMrrojMnvfvab7hs\/+tUZOww\/Ss3UPjx7XpS9eTfYBYvPO8JZQofOxNq16uIuuVPqKkmw4dyw6tcFJ5j14+FzHs4VPuyIhb+1PXSOJeoY4gQbGKX7w4A60ti5Yxj38\/T35P7IS539uSGftdQac1NyxNo926YbmPRPRzHe82V7NglIQAISkMBeCBxtYPZy0PQcfOOCj+2LuJKABCQgAQlIoGwCTTYwfNvCtWD7Iq4kIAEJSEACZxLw8ZUJNNnABFO+fYmxVgISkIAEJCCBegg03cDw7YtNTD0vq5VKQAIzCLhUAjsn0HQDE80LNrTz+\/Z4EpCABCQggV0QaLqB4RuYvnZxqx5CAvkJWIEEJCCBVQk02cDwbQtUsX0RVxKQgAQkIAEJlE2gyQaGb124FmxfxNUOCHgECUhAAhLYNYEmG5j0RtNvYNK4YwlIQAISkIAEyiXQdAND85J+A4O\/0FW5jQQkIAEJSEACKxJouoFZkatbS0ACEpCABCQwm8D0B5pvYPjWJQS2dIyvJCABCUhAAhIoj0DTDUz656P+uLyrsiIJSEACElibgPvXQ6DpBoZvW+Kq0nHEtBKQgAQkIAEJlEmg6QYmroTmhW9gsBHTSkACEtiegBklIIGpBGxgppJynQQkIAEJSEACxRBouoGJb12wxdyIhUggIwFTS0ACEqiFQNMNDJeUNi\/pmDklAQlIQAISkECZBJpvYPjvvaQq85paqcpzSkACEpCABKYRaLqBoXGJb13CTsPmKglIQAISkIAEchJouoHpg9eXgAQkIAEJSKAOAk03MHzrEt\/ChK3j2qxSAhKQgAQkUAyBLIU03cBAnCYmtYyVBCQgAQlIQAJlE2i+gSn7eqxOAhKQgASOEnBBkwRsYJq8dg8tAQlIQAISqJuADUzd92f1EpBAfgJWIAEJZCBgA5MBuiklIAEJSEACEjiPgA3Mefx8WgL5CViBBCQggQYJ2MA0eOkeWQISkIAEJFA7ARuY2m8wf\/1WIAEJSEACEticgA3M5shNKAEJSEACEpDAuQTqb2DOJeDzEpCABCQgAQlUR8AGprors2AJSEACEpDA+QRq38EGpvYbtH4JSEACEpBAgwRsYBq8dI8sAQlIID8BK5DAeQRsYM7jV8zTj4+P3evXrztsMUUNFEJ91jkA5ozQV0zfnrHL+o9+Vefj+snOzHDxxR+63\/3i7\/15OpNj+ngt919LnW\/f1vE7P30Hlh7bwCxNNNN+8UOXKf3ktPFDN\/mBTAtr4QmeWmotrU7YHdLFF7\/v\/uRf\/uHQdDHxmpjWUms9db59+g+txbyMGQqxgckA3ZQSkIAEJCABCZxHwAZmIj+68pIVxyi1Rv4TLTqlTp7b+lxz63xf49unPzkcqpU16P384+jaOWuiVvbmG645z05Zy75T1h1bE3Wm69g7amaMmL949yecx8e3HTbmH9\/9mTTVxbtvSVJ\/yfFQrUvuf+penBkFk7TOiw\/MDu198cTrq3f0vb\/ce3gob8TTWomRP86Bv6TYG6X7X7zjk\/rku3jHBDEO9euM+FR7MZCn\/+zFQN7+mtRn\/XP\/D1Hm0d8jXy7c4cAG5silXl5edtfX192LFy+629vbYkV9HAVbYp1\/+ed\/1n3tp9\/vvv\/d\/0yZs3jy3Kd\/9RebsocjhWKn8Pz8xy+7n\/zwW6M1\/uDb33xiMGW\/OWuokVr\/+e\/+uqOOOc9OWbsU\/6gTG3nZGy748Y5gYfnrT7\/zxPTQmXh2rffiR\/\/1v4B01nvKGbYQ5w5msKRQLLzQoRrgCNeYZw\/2Cn9tS41RK7nITQ2M11B\/f84OgzQX+VmXxvp1pnNTxryT\/Tz953jHyYvtzw35rGXfmGP8n37+38F59B3lPHyG8Vn29MCO\/rnY0VlWOQqXfnd3193f3+9Knsf79B3wHfAdaOMd4DNslQ\/IzJvawEy4AJqYm5ubTsnAd8B3wHfAd6C2d4DPsAkfddUtydTAVMfJgiUgAQlIQAISKIiADUxBl2EpEpCABCQggVECTn5JwAbmSxT1DK6urjqUVowfinj42IjlsmkNjENRT\/jYiG1pyRuKvOFjx2Ixt4WlFpTmwg9FPHxsxLawQ\/mIhaKG8LFjsZhb2qZ5Y29iKHwsfggfhY\/FX1tjedI5xqGoKXxsxNayQzmIhSJv+NixWMwtbdO8sTcxFD4WP4SPwsfiry3yoDQPfiji4WPHYjG3F2sDU9lN8oI+PDx0iDHlY\/FD+Ch8LD5rcyjNzZh6QvgofCz+lnWSj7whcvdj+CjWYPFZu5XIR17EmLxY\/BA+Ch+Lz9q1NZSHGDWE8FH4WHzEOIS\/Vr1DexPr505jzOEjxiH8tepk37H90znGURMWHzEO4bPnmRp8fGhvYpEby4P9GD5iPoTP2jU0tDexfu40xhw+YhzCX6PG2JP9+7nSGHP4iHEIH4WPxY9992RtYPZ0mwWehR8cfoAKLO1ZSdSJngV1ZhGo4Z45UC11jtXKu1rSOQ7VQp2Is5SgQ3WWUJs1zCdgAzOfWdYnavoB5BdXLfVSJ6LmrBc8kjzqo0bGI0v3O7XSyWriWdP9wxVR80pXd\/a2UR81Mj57w4U2KKmWhY60+DY2MIsj3WbD0n7YDp2aOhHzYRmr+QTgxy81xHj+Dj5xjABc4XtsXe556kTUEZaxmk8Aftw5Yjx\/h3WfoCZqWzdLnbvbwFR4b7W80PzQhcDMGFuxLH3HBPy52vHlVnq0Wt7JXHhtYHKRPzMvLzZiGxoDxiF8FD4Wn7W5RR3UE8JH4WPxt6yTfORFjMmNxQ\/ho\/Cx+KzdSuQjL2JMXix+CB+Fj8VnbQ6RmxpC+Ch8LD5iHMLPUW\/kJzc1hI\/FR4xD+KzNLeqImrD4iHEIf8s6ydfPncaYw0eMQ\/jW+RWB4EIENuFj8RHjED4KH4vP83uTDUxNN\/qhVl7G0IfQ0\/8qaUos1m9tqS1yMg6NxWJuC9uvh5wRw+IjxiH8rTWUO2LYqIdxKGJbWHL28xALxVz42LFYzC1t07yxN7HQ3FisX8NS06F90znGoVgfPjZia9mhHMRQmhM\/FPHwsRFbyw7lIIbSnPihiIePjdialjyhyBM+dm4s1u\/F2sDs5SY9hwQkIAEJSKAhAnMamIaweFQJSEACEpCABEomYANT8u1YmwQkIAEJ7ICAR1iDgA3MGlTdUwISkIAEJCCBVQnYwKyK180lIAEJ5CdgBRLYIwEbmD3eqmeSgAQkIAEJ7JyADczOL9jjSSA\/ASuQgAQksDwBG5jlmbqjBCQgAQlIQAIrE7CBWRmw2+cnYAUSkIAEJLA\/AjYw+7tTTyQBCUhAAhLYPQEbmNWv2AQSkIAEJCABCSxNwAZmaaLuJwEJSEACEpDA+QSO7GADcwSQ0xKQgAQkIAEJlEfABqa8O7EiCUhAAhLIT8AKCidgA1P4BVmeBCQgAQlIQAIfE7CB+ZiJEQlIQAL5CViBBCQwSsAGZhSPkxKQgAQkIAEJlEjABqbEW7EmCeQnYAUSkIAEiiZgA1P09VicBCQgAQlIQAJDBGxghqgYy0\/ACiQgAQlIQAIjBGxgRuA4JQEJSEACEpBAmQRsYIbvxagEJCABCUhAAgUTsIEp+HIsTQISkIAEJFAXge2qtYHZjrWZJCABCUhAAhJYiIANzEIg3UYCEpCABPITsIJ2CNjATLjrx8fHTsnAd8B3wHfAd6DGd2DCx1yVS2xgjlwbL+urV6+629tbJQPfAd+BI++Avyf8XVneO\/DJJ588\/YfwIx931U3bwBy5MhqYN2\/edHd3d939\/X2xevny5dNJrHOZO6qFJ+9kLbXWUqdMl\/kZgmOqWu5\/b3VyHj7Dnj4gdvaPDczEC72+vu5ubm6KFfVxFKx1nn9PcKyBJ3ed1opfqmqpE3611FpLnTI9\/3cSDFNNvftYx++zvckGZm836nkkIAEJSEACDRCwgdnJJV9eXnZ8VYjNd6TjmanPOo9zmrNCpnNoTVsr02mc5qyS6Rxax9fWwvP4SU5fYQNzOruinoyXuaiiBoqxzgEoZ4ZkeibAgcdlOgDlzJBMzwTYe7wWnr2yF3V31cAsSsbNJCABCUhAAhIoloANTLFXY2ESkIAEJCCBTQhUmcQGpsprs2gJSEACEpBA2wRsYNq+f08vAQlIID8BK5DACQRsYE6A5iMSkIAEJCABCeQlYAOTl7\/ZJSCB\/ASsQAISqJCADUyFl2bJEpCABCQggdYJ2MC0\/gZ4\/vwErEACEpCABGYTaL6Bubq66hDkwjJWEpCABCQgAQmUS6DpBoaG5eHhodzb2aYys0hAAhKQgASqI9B0A1PdbVmwBCQgAQlIQAJPBPI3ME9l5PmHb1\/4FobsWHzGSgISkIAEJCCBsgk03cBwNTQtIXwlAQlIQDJQpyAAAAwuSURBVAISqIFA6zU238C0\/gJ4fglIQAISkECNBJpvYPjTUaoaL9GaJSABCWxPwIwSyEug6QaGxiX+fBR2znV897PfdGjOM7Wu\/fc\/\/kf39e\/9rPv5v34+6wh\/+4\/\/1n3jR7969syf\/s0\/dcSfBY84rOe5sWXkYd3YmnTu1DOle8SY2ubkjufmWNhzB9Q957ml15KfOjjzEnvzM8TdDe01Nje0fixGvZ\/98rdjS57Nzc0Nkyn7854cOm9awFD+YM+7kK5lfOh81ERtsYb8jOeI54dyztlj6bVjLJbONWc\/+E653zl7unaYQNMNzDASoxKQQA0ErFECEmibQPMNDN\/CpGr7dfD0EpCABCQggToINN3AxJ+NUlvHtVllfgJWIAEJSEACOQk02cDwjQvQsX0RVxKQgAQkIAEJlE2gyQaGb1y4FmxfxGuQNUpAAhKQgARaJtBkA9PyhXt2CUhAAhKQwB4InNjA7OHo788Qf0LCY4xVEpCABCQgAQmUTaDpBoaGhT8hlX1FVicBCUhAArsh4EEWI9B0A7MYRTeSgAQkIAEJSGBTAk02MHzzEpRjjPXbmKCilYAEdkrAY0lgNwSabGDS26NpCaVxxxKQgAQkIAEJlEugyQaGhoVvXLgWbCpiSgISWImA20pAAhJYiECTDQwNC00MDLGpiCkJSEACEpCABMom0GQDU\/aVWN2KBNxaAhKQgAR2QqDJBoZvXPgWhjvEpiKmJCABCUhAAhIom0CTDQxXQhMTlnGI2GpyYwlIQAISkIAEFiHQbAMDPZoWrJKABCQgAQlIoFwCQ5U13cAAJP3zEWNiSgISkIAEJCCBsgk03cDQsMS3MGHLvi6rk4AEJCCB7QmYsUQCTTcwJV6INUlAAhKQgAQkcJxA0w0M37rEtzBhjyNzhQQkIIFtCZhNAhL4mEDTDQw4aGJSy1hJQAISkIAEJFA2geYbGL554YrCMlYSkEBKwLEEJCCB8gg03cDQtKTfwOCXd0VWJAEJSEACEpBAn0DTDUwfhn6ZBKxKAhKQgAQk0CdgA9Mnoi8BCUhAAhKQQPEEmm5g+PMRfzYK4X98Y0YkIAEJSEACEiiNQNMNDJdB0xLCVxKQgAQkIAEJLEBg5S2ab2BW5uv2EpCABCQgAQmsQMAGZgWobikBCUhAAtkJWMDOCdjA7PyCPZ4EJCABCUhgjwRsYPZ4q55JAhLIT8AKJCCBVQnYwKyK180lIAEJSEACEliDgA3MGlTdUwL5CViBBCQggV0TsIHZ9fV6OAlIQAISkMA+CdjA7PNe85\/KCiQgAQlIQAIrErCBWRHulls\/Pj52r1+\/7rBb5p2bi\/p+94u\/7y6++MPcRzddT5018ARKLbXWUmcw\/b8\/+Z++p8BYSLXcv3UudOEbbLPXBmYDdGWliB+6sqr6uBrq\/JN\/+YePJwqLUCcNTGFlDZZTS6211Alkav3dL\/4Xw6JFnb6ny15RLUxrqXPZ23m+mw3Mcx56EpCABCQggYYJ1HN0G5iJd0W32xd\/Bnl8fPv0Z5vHd3\/Cyak4xlo1XHzx+3dfp\/++e\/v2cdZ5L979qSh95tQ62efY2d6vmX4fFyNnmlsnez2u\/C6QAz323rW5tfafn+tTA5r73KE6L3rvSLrv2Fy6bsr44t19T1nHmqg1fXeJj2nq\/hcj5033H1p38e4MKOqKOnmOOLYv4oj4ezv9Z4RnEM9FTvxTlNZ6yvP9Z6gJnVtXf99z67yYeL\/9vHP9qXXGuj1aG5gjt3p5edldX193L1686G5vb5\/pJz\/8VvfrT7\/zLNZfs5VPfRwFu1bOr\/30+90Pvv3NWef99K\/+ovv8xy+\/fIb6qPP\/\/I\/vfRmbUi\/7kH9sLXfBnYyt6c+x59CZok5s\/5khnzPOzT20z1jsL\/\/8zzrqxabrqBGm2DS+5pg60Jwc1DdUJ9zgN7TX2NzQ+rEYOXiPxtbEXNT6x\/\/93ya\/p\/CYsj9rqCVyHbKHzk6eeGejTix7snd\/P9byDHHWsC\/jOeJ59pnzTH8tNQ7df3\/dHH+Juvr5zq2TO4Bzf9+l\/al1so7PMD7L4L8n2cAcuU0u\/e7urru\/v1cy8B3wHfAd8B2o7h3gM+zIR12V0zYwE66NJubm5qZTMvAd2Ps74Pl8x\/f3DvAZNuGjrrolNjDVXZkFS0ACEpCABCRgA+M7IIGCCFiKBCQgAQlMI2ADM41TUauurq46lBaFH4p4+NiI5bJpDYxDUU\/42IhtackbirzhY8diMbeFpRaU5sIPRTx8bMS2sEP5iIWihvCxY7GYW9qmeWNvYih8LH4IH4WPxV9bY3nSOcahqCl8bMTWskM5iIUib\/jYsVjMLW3TvLE3MRQ+Fj+Ej8LH4q8t8qA0D34o4uFjx2IxtxdrA1PZTfKCPjw8dIgx5WPxQ\/gofCw+a8e1zmyamzH1hPBR+Fj8dSoZ3pV85A2xqh\/DR7EGi8\/arUQ+8iLG5MXih\/BR+Fh81q6toTzEqCGEj8LH4iPGIfy16h3am1g\/dxpjDh8xDuGvVSf7ju2fzjGOmrD4iHEInz3X0NDexCI3lrz9GD5iPoTP2jU0tDexfu40xhw+YhzCX6PG2JP9+7nSGHP4iHEIH4WPxY9992RtYPZ0mwWehR8cfoAKLO1ZSdSJngV1ZhGo4Z45UC11jtXKu1rSOQ7VQp2Is5SgQ3WWUJs1zCdQVAMzv\/z2nqjpB5BfXLXUS52Imkt9q6I+amRcap011lUTz5ruH66Imkt9L6I+amRcSp0l1VIKk34dNjB9IpX4pf2wHcJGnYj5sIzVfALw45caYjx\/B584RgCu8D22Lvc8dSLqCMtYzScAP+4cMZ6\/w7pPUBO1HcnS5LQNTIXXXssLzQ9dCMyMsUoCJRLw56rEW2m7plreyVy3ZAOTi\/yZeXmxEdvQGDAO4aPwsfiszS3qoJ4QPgofi79lneQjL2JMbix+CB+Fj8Vn7VYiH3kRY\/Ji8UP4KHwsPmtziNzUEMJH4WPxEeMQfo56Iz+5qSF8LD5iHMJnbW5RR9SExUeMQ\/ir1TmwMfn6udMYc\/iIcQh\/YLvVQuTr505jzOEjxiH81YpKNo58hMgZPhYfMQ7ho\/Cx+Dy\/N9nAVHijvIyhKD987Fgs5ra2x+piPrR1beQbyh0xLGsQ4xD+1hrKHTFs1MM4FLEtLDn7eYiFYi587Fgs5pa2ad7Ym1hobizWr2Gp6dC+6RzjUKwPHxuxtexQDmIozYkfinj42IitZYdyEENpTvxQxMPHRmxNS55Q5AkfOzcW6\/dibWD2cpOeQwLtEvDkEpBAgwRsYBq8dI8sgakE+Po5XYuP0tih8ZR1rAlN2Ye1x9bFmr499JxxCUigTgI2MHXem1WXRKCRWqIhSL+6jqPHXPhTLM\/EXlj8\/nPEYo4x89gQPsKfYlmjJCCBfRCwgdnHPXoKCaxGgOYA0UigNBHxOX6s5bn+XvjE0zUxZm5Ih+aJ99cTUxKQwH4I2MDUf5eeQAKrEohG4JQkPEtTguY+z7PxTP\/5Qz5xxHPYEL6SgAT2RcAGZl\/36WkkkIVA2mz0C2AO0Uz054gx14\/3fdawth8f8lmbamiNMQlIoH4C5zcw9TPwBBKQwIkEaBSmPjpn7dieNDJjezGfamwv5yQggXoJ2MDUe3dWLoGiCNA0jDUWabGs66\/v++l6xjyDPSbWpTq23nkJ5CJg3vMI2MCcx8+nJbBrAjQCNBap+geOOdb258b8dD17pH7\/OeZDzKVjfEQsLONQxLBKAhLYDwEbmP3cpSeRwCoEaCxS9ZPE3FC8Hzvks8fQXMSxQ4pnhub6sVirDQJaCdRNwAam7vuzeglIQAISkECTBGxgmrx2Dy2B\/ASsQAISkMA5BGxgzqHnsxKQgAQkIAEJZCFgA5MFu0nzE7ACCUhAAhKomYANTM23Z+0SkIAEJCCBRgnYwGS6eNNKQAISkIAEJHA6ARuY09n5pAQkIAEJSEAC2xL4MpsNzJcoHEhAAhKQgAQkUAsBG5habso6JSABCUggPwErKIaADUwxV2EhEpCABCQgAQlMJWADM5WU6yQgAQnkJ2AFEpDABwI2MB9AaCQgAQlIQAISqIeADUw9d2WlEshPwAokIAEJFELABqaQi7AMCUhAAhKQgASmE7CBmc7KlfkJWIEEJCABCUjgicD\/BwAA\/\/9uMWXQAAAABklEQVQDAHnwLN5Ny2PVAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:9574e0d7]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AezaPc8ey3kf8NvGqQQXCaQUASgYYKOkTkEChti4ThpWYpdPwMISoO\/AuOCXYKcmqVS4ClzoEyQVAQMEVNiCXRiCCgEy\/4958czZs\/f7y8zu\/oRzcXavmZ2d+c39PPclnvPnf\/I\/AgQIECBAgMDCBP58538ECBAgQIDAmQKG9xZQwPQ+Ae8nQIAAAQIEzhZQwJxN5gECBAj0F7ACAlsXUMBs\/RNg\/wQIECBAYIECCpgFHpolE+gvYAUECBDoK6CA6evv7QQIECBAgMAFAgqYC9A80l\/ACggQIEBg2wIKmG2fv90TIECAAIFFCihgLjo2DxEgQIAAAQI9BRQwPfW9mwCBmwg8f\/78JvOYhACBOwvccHoFzA0xTUVgSQLHvvTn+udytef0tVH5tm37c9325Tq5aSR\/LD5+\/LjLcxmXNpFrQYDAegUUMOs9WzsjcFRg3xf9XD65tlBoJ6++9Fckd86YjK9n2zb5dp656xqTtp6dGye3eQEAKxJQwKzoMG2FQA+BKhqm704hkb7k0+Y+120kl742d+p1nqvIPHmu2lxPI2OnOfcECCxXQAGz3LOzcgJXC+QLf\/rFnvvkr5788wSnzFNj0ubdic+Pfv0n+a83zUXyFU1672XGZu5DsffhW3WYhwCBmwkoYG5GaSIC6xXIl34KgOwwbe5zfevI3InMnzhn\/nouz+TZitxXZMyhqHFaAgTGF1DAjH9GVkjgVgIPnydFxLGXzo2pImOub26+jEukL209nzY5QYDA+gQUMOs7UzsicJZAvuTzpZ+H0uY+1xXJ5TptRd2nvVVk7ulcWctcPuOSr8i4RPLV5loQILBeAQXMes92vJ1Z0WIFUhRMozaTfAqJuq82ufTlPm3uc91Gculrc6de57mKeib3mbPutQQIrFdAAbPes7UzAicL1Bd\/2pMfagbmuRQObSTXDNnlvu3PdXI1JtfJTSP5GqMlQIBACWypgKk9awkQ+CwwLQz23U\/znx99+meaz30bT4Mmf7T9uZ50PxU5ybcxHeOeAAECEVDAREEQILAagRQ\/q9mMjRAYQmDMRShgxjwXqyJAgAABAgQOCChgDuDoIkCAAIH+AlZAYE5AATOnMsl9+vRpJxj4DPgM+Az4DCzxMzD5SlvNrQLmyFHmw\/qLX\/xi9+rVK8HAZ2CTnwE\/+37\/Lfsz8LOf\/ezp\/4Qf+bpbXLcC5siRpYD5zW9+s3v37t3uw4cPi423b98+7XTp+6gzsJ+xP4vHzue3P\/35rqLOdOT22H5utfYySXvqnBlbceozj9rPqeu5dtw\/\/5f\/\/vT77R\/\/2\/8c5nf03JkcyqWvHNrzST5RffvajKlox2SufIc9Aa3sDwXMiQf64sWL3cuXLxcbWX+2mnbJ+6i1Zx9b2U\/teUntsfP5w49+sqtYwr6O7edWeyiTtKfOmbEVpz7zqP2cup5rx\/3hP\/0kvw6ePlPXznWr5+fO5FAuffXu9nyST1TfvjZjKtoxNdcT0Mr+UMCs7EBthwABAgQIbEFAAbOFU\/68x2fPnu3yV4lpP9+e8c+YQ7MP+xnzbLIq5xOFcWNt5\/PHH\/xol3+N9Mcf\/HBc9DNWtrbzOWPrZw1VwJzFtdzB9QOx3B18d+X2812P0e6cz2gn8t31rO18Urj8y3\/9H9\/d5ILv1nY+9zqK4QuYe23cvAQIECBAgMByBRQwyz07KydAgAABAvsEVp9XwKz+iG2QAAECBAisT0ABs74ztSMCBAj0F7ACAncWUMDcGdj0BAgQIECAwO0FFDC3NzUjAQL9BayAAIGVCyhgVn7AtkeAAAECBNYooIBZ46naU38BKyBAgACBuwooYO7Ka3ICBAgQIEDgHgIKmHuo9p\/TCggQIECAwKoFFDCrPl6bI0CAAAEC6xS4TwGzTiu7IkCAAAECBAYRUMAMchCWQYAAAQIECJwuoIA53cpIAgQIECBAYBABBcwgB2EZBAgQ6C9gBQSWI6CAWc5ZWSkBAgQIECDwRUAB8wVCQ4BAfwErIECAwKkCCphTpYwjQIAAAQIEhhFQwAxzFBbSX8AKCBAgQGApAgqYpZyUdRIgQIAAAQJfBRQwXyn6X1gBAQIECBAgcJqAAuY0J6MIECBAgACBgQSaAmagVVkKAQIECBAgQOCAgALmAI4uAgQIECBwVMCALgIKmC7sXkqAAAECBAhcI6CAuUbPswQIEOgvYAUENimggNnksds0AQIECBBYtoACZtnnZ\/UE+gtYAQECBDoIKGA6oHslAQIECBAgcJ2AAuY6P0\/3F7ACAgQIENiggAJmg4duywQIECBAYOkCCphrT9DzBAgQIECAwMMFFDAPJ\/dCAgQIECBA4FoBBcy1gp4nQIAAAQIEHi6wiALm+fPnd4d5xDvuvgkvIECAAIETBQxbusCwBYyCYukfLesnQIAAAQL3Exi2gLnfls1MgACB\/gJWQIDAdQLdC5j8TUtFbSX3ua4214ncJ3JdkfuKNpfrab7NpS\/3ggABAgQIEFieQNcCJkXEx48fdxW5D2Hu2zbX6Us+kevkErmvaPO5nubbXPpynzlOiU+fPu0qThlvDIGxBayOAIG1CtR3Vdq17jH76lrAZAEpIipyvy9ScMz11bNp2\/5949sx51y\/efNm9+rVq6d4\/\/79OY8aS4AAAQIEHibwq1\/96um7Kt9Z+e562Isf\/KLuBUwKjTbO2X+KlkufPec9Gfvu3bvdhw8fnuL169dJiSsEPEqAAAEC9xHId1R9X719+\/Y+Lxlg1u4FTGuQgqS9H+n6xYsXu5cvXz7Fs2fPRlqatRAgQIAAga8C+Y6q76t8d33tWNlF1wImf3uSoqUi9+Wb6+Trfq6tMRmXmBvT5r4d\/3yX8blv+10TIECAAAECyxDoWsCEKEVERe7bSD731eY60d7nuo1p\/\/R+Ojb9ieTTCgIECBAgQGCPwEDp7gXMQBaWQoAAAQIECCxEQAGzkIOyTAIECBDYISDwVUAB85XCBQECBAgQILAUAQXMUk7KOgkQ6C9gBQQIDCOggBnmKCyEAAECBAgQOFVAAXOqlHEE+gtYAQECBAh8EVDAfIHQECBAgAABAssRUMAs56z6r9QKCBAgQIDAIAIKmEEOwjIIECBAgACB0wWWVMCcvisjCRAgQIAAgVULKGBWfbw2R4AAAQIE1imggFnnudoVAQIECBBYtYACZtXHa3MECBDoL2AFBO4hoIC5h6o5CRAgQIAAgbsKKGDuymtyAgT6C1gBAQJrFFDArPFU7YkAAQIECKxcQAGz8gO2vf4CVkCAAAECtxdQwNze1IwECBAgQIDAnQUUMHcG7j+9FRAgQIAAgfUJKGDWd6Z2RIAAAQIEVi9w9wJm9YI2SIAAAQIECDxcQAHzcHIvJECAAAECRwUMOCKggDkCpJsAAQIECBAYT0ABM96ZWBEBAgT6C1gBgcEFFDCDH5DlESBAgAABAt8XUMB830SGAIH+AlZAgACBgwIKmIM8OgkQIECAAIERBRQwI56KNfUXsAICBAgQGFpAATP08VgcAQIECBAgMCeggJlT6Z+zAgIECBAgQOCAgALmAI4uAgQIECBAYEyB+QJmzLVaFQECBAgQIEDgSUAB88TgDwIECBAgcL2AGR4noIB5nLU3ESBAgAABAjcSUMDcCNI0BAgQ6C9gBQS2I6CA2c5Z2ykBAgQIEFiNgAJmNUdpIwT6C1gBAQIEHiWggHmUtPcQIECAAAECNxNQwNyM0kT9BayAAAECBLYioIDZyknbJwECBAgQWJGAAuaGh2kqAgQIECBA4DECCpjHOHsLAQIECBAgMC9wUVYBcxGbhwgQuEbgT3\/717uKa+b5s7\/5u13FNfOM8myZpD22ptp3xlYce+aS\/nrP3LPVN23nxl6Ta+c\/Nk+N3Teu+tu2xs7lqm\/a1tg2X7m0dSa5rqhc+8zcdY1Pe6w\/YxLtuNwn2twarxUwazxVeyJAgACB0wWMXKSAAmaRx2bRBAgQIEBg2wIKmG2fv90TINBfwAoIELhAQAFzAZpHCBAgQIAAgb4CCpi+\/t5OoL+AFRAgQGCBAgqYBR6aJRMgQIAAga0LKGC2\/gnov38rIECAAAECZwsoYM4m8wABAgQIECDQW0AB0\/sEvJ8AAQIECBA4W0ABczaZBwgQIECAAIHeAgqY3ifg\/QQIECBAgMDZAgqYs8k8QIAAAQL9Baxg6wIKmK1\/AuyfAAECBAgsUEABs8BDs2QCBPoLWAEBAn0FFDB9\/b2dAAECBAgQuEBAAXMBmkcI9BewAgIECGxbQAGz7fO3ewIECBAgsEgBBcwij63\/oq2AAAECBAj0FFDA9NT3bgIECBAgQOAigYUWMBft1UMECBAgQIDASgQUMCs5SNsgQIAAAQJHBVY0QAGzosO0FQIECBAgsBUBBcxWTto+CRAg0F\/ACgjcTEABczNKExEgQIAAAQKPElDAPEraewgQ6C9gBQQIrEZAAbOao7QRAgQIECCwHQEFzHbO2k77C1gBAQIECNxIQAFzI0jTECBAgAABAo8TUMA8zrr\/m6yAAAECBAisREABs5KDtA0CBAgQILAlgUcWMFtytVcCBAgQIEDgjgIKmDvimpoAAQIECFwvYIY5AQXMnIocAQIECBAgMLSAAmbo47E4AgQI9BewAgIjCihgRjwVayJAgAABAgQOCihgDvLoJECgv4AVECBA4PsCCpjvm8gQIECAAAECgwsoYAY\/IMvrL2AFBAgQIDCewCoLmOfPn++VPtS39yEdBAgQIECAwFACqyxgPn78uBf5UN\/eh7p2eDkBAgQIECAwFVhlATPdpHsCBAgQIEBgXQJHC5hHbjf\/eqeifW\/l0lY+121UPm3yc+1cLmMT6RMECBAgQIDAMgSGKmDyr3cqqqhIW7m0uS\/a3Fe0+epPm3zG5Hoa1Zf+XE\/73RMgQIAAgQsFPHZngaEKmBQRFbXvaXGR++o7pT00\/lDfdO5Pnz7tKqZ97gkQIECAwCgC3\/z+d7tEvrNGWdM91jFMAZPCJQVFRbvZ5NKfaPOPvH7z5s3u1atXT\/H+\/ftHvtq7CBAgcL6AJzYr8Bf\/8Pe7H\/\/6l0\/fV\/nuWivEMAXMPuAqWlLEJOp+3\/h75d+9e7f78OHDU7x+\/fperzEvAQIECBC4SuBf\/\/Kvdr\/96c+fvq\/evn171VwjPzxMAVPFSQqURKFN87mvvoyraPPVf8v2xYsXu5cvXz7Fs2fPbjm1uQisUcCeCBDoJPDHH\/xw94cf\/eTp+yrfXZ2WcffXDlPAZKcpQtpILjGXO5av\/rRtZK7cV5vrxPQ+OUGAAAECBAiMKTBUATMmkVUtUsCiCRAgQGDVAostYPyNyao\/lzZHgAABAgQOCiy2gDm4q\/6dVkCAAAECBAjcUUABc0dcUxMgQIAAAQLnCJw+VgFzupWRBAgQIECAwCACCphBDsIyCBAgQKC\/gBUsR0ABs5yzslICBAgQIEDgi4AC5guEfSwb2AAAEABJREFUhgABAv0FrIAAgVMFFDCnShlHgAABAgQIDCOggBnmKCyEQH8BKyBAgMBSBBQwSzkp6yRAgAABAgS+CihgvlK46C9gBQQIECBA4DQBBcxpTkYRIECAAAECAwkoYJrDcEmAAAECBAgsQ0ABs4xzskoCBAgQIDCqQJd1KWC6sHspAQIECBAgcI2AAuYaPc8SIECAQH8BK9ikgAJmk8du0wQIECBAYNkCCphln5\/VEyDQX8AKCBDoIKCA6YDulQQIECBAgMB1AgqY6\/w8TaC\/gBUQIEBggwIKmA0eui0TIECAAIGlCyhgln6C\/ddvBQQIECBA4OECCpiHk3shAQIECBAgcK3A8guYawU8T4AAAQIECCxOQAGzuCOzYAIECBAgcL3A0mdQwCz9BK2fAAECBAhsUEABs8FDt2UCBAj0F7ACAtcJKGCu8\/M0AQIECBAg0EFAAdMB3SsJEOgvYAUECCxbQAGz7POzegIECBAgsEkBBcwmj92m+wtYAQECBAhcI6CAuUbPswQIECBAgEAXAQVMF\/b+L7UCAgQIECCwZAEFzJJPz9oJECBAgMBGBToVMBvVtm0CBAgQIEDgJgIKmJswmoQAAQIECDxAwCu+CihgvlK4IECAAAECBJYioIBZyklZJwECBPoLWAGBYQQUMMMchYUQIECAAAECpwooYE6VMo4Agf4CVkCAAIEvAgqYLxAaAgQIECBAYDkCCpjlnNVmV\/pnf\/N3u2l0whj2ta3PPRc5955jubn+do3VfyzX9p96XXO3bftsmz903T5T1+34yu1r27F1vW9s5U8dV+P3tTVP2rkxyR+KP\/3tX+8S7bM1PvmKtv+e1\/XutPWeWkPbpn8u6pm5tn2+7T91nn3Pt3Plup2vfabyGTON6ks77dvqvQJmqydv3wQIECBAYMECCpglHZ61EiBAgAABAk8CCpgnBn8QIECAAAECSxI4p4BZ0r6slQABAgQIEFixgAJmxYdrawQIECAwgoA13ENAAXMPVXMSIECAAAECdxVQwNyV1+QECBDoL2AFBNYooIBZ46naEwECBAgQWLmAAmblB2x7BPoLWAEBAgRuL6CAub2pGQkQIECAAIE7Cyhg7gxs+v4CVkCAAAEC6xNQwKzvTO2IAAECBAisXkABc\/cj9gICBAgQIEDg1gIKmFuLmo8AAQIECBC4XuDIDAqYI0C6CRAgQIAAgfEEFDDjnYkVESBAgEB\/ASsYXEABM\/gBWR4BAgQIECDwfQEFzPdNZAgQINBfwAoIEDgooIA5yKOTAAECBAgQGFFAATPiqVgTgf4CVkCAAIGhBRQwQx+PxREgQIAAAQJzAgqYORW5\/gJWQIAAAQIEDggoYA7g6CJAgAABAgTGFFDAzJ+LLAECBAgQIDCwgAJm4MOxNAIECBAgsCyBx61WAfM4a28iQIAAAQIEbiSggLkRpGkIECBAoL+AFWxHQAGznbO2UwIECBAgsBoBBcxqjtJGCBDoL2AFBAg8SkAB8yhp7yFAgAABAgRuJqCAuRmliQj0F7ACAgQIbEVAAbOVk7ZPAgQIECCwIgEFzIoOs\/9WrIAAAQIECDxGQAHzGGdvIUCAAAECBG4osKoC5oYupiJAgAABAgQGFlDADHw4lkaAAAECBB4gsMhXKGAWeWwWTYAAAQIEti2ggNn2+ds9AQIE+gtYAYELBBQwF6B5hAABAgQIEOgrsIgC5vnz599Rmt5\/p\/PLzSljvgzVECCwbQG7J0BggQLDFzApRD5+\/PiVdnr\/tWNy0T4z6XJLgAABAgQILFxg+AJm4b6WT+C4gBEECBAgcLbAwwuY\/A1KRbvayqWtfF3vazMufRW5r0gu121b18kncl+Re0GAAAECBAgsQ+ChBUyKhfyrnYrcF1Pl0lY+1+nf12Zc+ipyn\/HTSH46ps2lL\/fT5zZyb5sECBAgQGBxAg8tYKY6KRwqlwKionKntPVM2n3j2\/e0Y\/JMRZufu\/706dOuYq5fjgABAgQIjCDwze9\/t0vkO2uE9dxrDV0LmKdNff4jRUSKjIrPqZP\/qWeqPfnBzwPrmWo\/p\/b+8+bNm92rV6+e4v3793vH6SBAgAABAj0F\/uIf\/n7341\/\/8un7Kt9dPddyz3d3LWBSuNxyc9fMd+zZd+\/e7T58+PAUr1+\/vuWyzUWAAAECBM4W2PfAv\/7lX+1++9OfP31fvX37dt+wxecfWsDkbzpSKFTkPoJpK5c2uVNi+lzuT3kuYzI276rIffL74sWLF7uXL18+xbNnz\/YNkydAgAABAl0F\/viDH+7+8KOfPH1f5bur62Lu+PKHFjDZRwqFitxXVK7aNl\/XadOftiL3FZVLm1zb5jpR+brOfSL3ggABAgROFTCOQF+Bhxcwfbfr7QQIECBAgMAaBBQwazhFeyCwQQFbJkBg2wIKmG2fv90TIECAAIFFCihgFnlsFt1fwAoIECBAoKeAAqanvncTIECAAAECFwkoYC5i6\/+QFRAgQIAAgS0LKGC2fPr2ToAAAQIEFipwYQGz0N1aNgECBAgQILAKAQXMKo7RJggQIEBgEQIWeTMBBczNKE1EgAABAgQIPEpAAfMoae8hQIBAfwErILAaAQXMao7SRggQIECAwHYEFDDbOWs7JdBfwAoIECBwIwEFzI0gTUOAAAECBAg8TkAB8zhrb+ovYAUECBAgsBIBBcxKDtI2CBAgQIDAlgQUMI88be8iQIAAAQIEbiKggLkJo0kIECBAgACBewnMzauAmVORI0CAAAECBIYWUMAMfTwWR4AAAQL9BaxgRAEFzIinYk0ECBAgQIDAQQEFzEEenQQIEOgvYAUECHxfQAHzfRMZAgQIECBAYHABBczgB2R5BPoLWAEBAgTGE1DAjHcmVkSAAAECBAgcEVDAHAHS3V\/ACggQIECAwFRAATMVcU+AAAECBAgML6CAOXpEBhAgQIAAAQKjCShgRjsR6yFAgAABAmsQuPMeFDB3BjY9AQIECBAgcHsBBcztTc1IgAABAv0FrGDlAgqYlR+w7REgQIAAgTUKKGDWeKr2RIBAfwErIEDgrgIKmLvympwAAQIECBC4h4AC5h6q5iTQX8AKCBAgsGoBBcyqj9fmCBAgQIDAOgUUMOs81\/67sgICBAgQIHBHAQXMHXFHmvrTp0+79+\/f79KOtK5L15J92M+levd\/7pvf\/273H\/7f\/96lvf\/b7v8Gn7f7G1\/zhrWdT35u1vTzc83ZHnp2rQXMoT1vsq9+wNeyefsZ+yS\/+f0\/7f7j\/\/8\/Yy\/yjNX5vJ2B1WHo2s5nbT8\/9\/pIKGDuJWteAgQIECCwOIHlLFgBc+JZpcJfctQ2l7iHbz7\/64hpLHk\/c2dw7X5an7n5b5Wbe89crvbzzee\/ifmmOb+5dVR\/2zeXa\/vrusalrVzbJj+NY\/3T8bmv\/ex7ts3PXWeOacyNa3M1vs2118f6a2yNS1u5dj\/JH4p6pm1r\/FwufW3+FteZcy5q7nY\/lZsbvy9Xz+xr9z2X\/L5nKp8xFYdy6atxtZ9vJj8\/3zQ\/S6dcZ86aa42tAubIqT579mz34sWL3Zs3b3avXr1abGT92Wrape3jx7\/+5W4a2cdS9zPnf+1+Wp+5+W+Vm3vPXO4\/\/9\/\/lePZpZ3rb9dT\/cdybX9d17NpK9e2yU\/jWP90fO7nzif5inbOuesa17Zz49pcjW1z7fWx\/hpb49JWrt1P8oeinmnbGj+XS1+bP\/d6bnzmnIsa2+6ncnPj9+XqmX3tvueS3\/dM5TOm4lAufTUuPzf5AUpbuUvazBmbfIfluyxzrikUMEdOM4f+7t273YcPHwQDnwGfAZ8Bn4HFfQbyHXbkq26R3QqYE44tRczLly93goHPwNo\/A\/bnM76+z0C+w074qlvcEAXM4o7MggkQIECAAAEFjM8AgYEELIUAAQIEThNQwJzmZBQBAgQIECAwkIACZqDDuMdSnj9\/vktM504u8d38Mu7m1p1cYhk7+HaVWXPi28y\/XyWX+Pe75fyZNSemK04uMc2Pej+31uQS0zUnl5jmR7qfW19yiek6k0tM8yPd71vfXD65xEjrn65lbn3JJebGzuWn47Zwr4BZ8SnnQ\/7x48ddIte11Vwnl8h15ZfQzq03uewlkesl7CNrzFqz5kSuk0vkOrlErpNbQmStWXMi17XmXCeXyHXlR23n1phc1p\/Ida0918klcl35kdq5dSWXNSdyXevNdXKJXFd+pHbfuubyyWUviVyPtI9ay9y6ksuaE7luxyaXaPPVv7V2qAJma\/j2S6AE8guprrV9BdZ2FvbT9\/N07O3HzudY\/7H519yvgFnx6frgj3+4+X9RifFXaoVrEvC7YfzTzO+FxIkr3eQwBcwmj32Zm84P89p+8WY\/iextmafy7aprH9lLrr\/tcUXgvgJr\/MzlZyiRvd1Xb7mzK2CWe3Ynrzw\/APlBOPkBAwlcIFCfs3zWcn3BFB55sEDOKed19WtNQKCDgAKmA\/ojX7m2X1DZT\/yqzbUgQOB8gfwMral4yX6iUG2uxboFFDArPt\/8IK\/pF1T2ksiRVZtrsXkBAGcK+N1wJpjhQwooYIY8ltstKr+oKmrWfPlXLteVX2qbPSxxP\/vWvS8\/+vnsW\/e+\/Oj7ade3bw\/78u2zo17Xz0zaWuOS91N7aNul7mffuvfl2z1v6VoBs+LTzoe9jXarlW9zS7nO2qdrTS4xzT\/k\/oqXZM2J6RTJJab50e+z5sR0ncklpvlR7+fWmlxiuubkEtP8SPfT9eW+jXatlW9zo11njXNrmssnl5gbP0pubn3JJaZrTC4xzW\/xXgGzxVO3ZwIECBAgsHABBczCD3C329kBAQIECBDYnIACZnNHbsMECBAgQGD5AtcXMMs3sAMCmxJo\/6PNXhufW8NcLutr86dc55mKdnzlzm1PnSPjKs59xy3HZw23nM9cBEYVUMCMejLWNZTAsS+Fuf65XG0qfW1Uvm3b\/ly3fblObhrJH4v8B4B5LuPSJnJ9bWSeNvbNlzFZQ\/pzXTF3n1xibsw0n\/s28ky9p83Xdfrr+px233N5V0XGVJwyd8bOjUu+ovrrftpWf9aQvrrXjitgZdcJKGCu8\/P0hgT2fSnM5ZPb90VSfemvSK6lzH31VZtcjcl15ds2+Rqzr60xaevZfWNPzddcGV9zJpdIbl\/U2Lm2ntnXN83X+GNt1pQ4Nq7tz\/hEcnlvXed+LjKmYq6\/cpknUfdtm3zNkTb36c\/1NJIXBLYmoIDZ2onbb1eBfAnly2e6iOTSl3za3Oe6jeTS1+ZOvc5zFZknz1Wb62lk7DS37z5j5+aay2VsO8\/0Pn3TXO6nUePm8tU39\/70JZ\/I9aGouTMm4xPJ5X4uDvXNjU8ucyZy3Ubmmuan9zV+39jka8x8K0tg2QIKmGWfn9U\/UCBfINMvhdwnf4tlnDJPjUmbdyfadyff3td18hWVO9RmbOY+FIeer76aJ\/eZK\/e5rsh98nU\/12bMNEqX4g8AAALqSURBVDJumst98reKzJeYmy\/5fetOvmLu2XNyNU\/ac54zlsAWBBQwWzhle3yoQL5s8gWXl6bNfa5vHZk7kfkT58xfz+WZPFuR+4qMORQZl+cyJtfHYjru2Pjqzzva67pPW1H9vdqsI\/urNteJ3F+6pjybOSpyP50rufRP8+4JbEFAAbOFU7bHRQjky+jYQufG5AssMdc3N1\/GJdKXNs9WJHdp1FyXPn\/qc7XWak997pJx5+xpbmzWmPwl786zlzznGQJbEVDAbOWk7XMicNltvlTqCylt7tuZkst92oq6T3uryNzTubKWuXzGJV+RcYnkq831CJE1HltTxrQxt+7MkTFzfffK5Z33mvvcebP3kdZz7vqNJ3CKgALmFCVjCJwhkC+OadTjyefLpe6rTS59uU+b+1y3kVz62typ13muop7Jfeas+3u0mT\/vucfc957z2NrbfbXXt1hX5sv7D82V\/ow7NEYfgTULKGA6na7XLlcgXxrXfHnU85mjIrlWJPfVV21yNSbXlW\/b5GvMI9q8r96f6\/adyU9zbX9dnzKmxqbN+DaSm4uMyRrm+s7NXTJPnklkHee+L+PzXJ6vyH3yxyLjTx17bC79BEYWUMCMfDrWNozA9Ath3\/00XxuY5nPfRo1r27Y\/121frpObRvKPjlpDvTdfoInkK7evzbg2Mq7uc13R5uq62oxpr3NfkTWkr+7bNn3t\/fS67c915kk7HdfeZ0xFxiba\/n3X+8YlXzF9NvlpLu+ey0\/HuSewYIGvS1fAfKVwQWB7Avf4ssuciX2abV+u90U9v69\/Ll\/PtG3GtfeXXp8yT8ZUXPqea57Lu6953rMEliSggFnSaVkrAQIECPQV8PZhBBQwwxyFhRAgQIAAAQKnCihgTpUyjgABAv0FrIAAgS8CCpgvEBoCBAgQIEBgOQIKmOWclZUS6C9gBQQIEBhEQAEzyEFYBgECBAgQIHC6gALmdCsj+wtYAQECBAgQeBL4NwAAAP\/\/FZDRJwAAAAZJREFUAwC\/0bAOfEXpGgAAAABJRU5ErkJggg==","height":337,"width":560}}
%---
%[output:87f160f2]
%   data: {"dataType":"text","outputData":{"text":"[07:24:50][INFO]  ON の割合: Morgan [0.003 0.012 0.012]、MACCS [0.054 0.127 0.277]\n","truncated":false}}
%---
%[output:26c7d7e6]
%   data: {"dataType":"text","outputData":{"text":"[07:24:51][INFO]  --- F03 | セクション 6: まとめ  [Foundation L1] ---\n","truncated":false}}
%---
%[output:6d3e3bca]
%   data: {"dataType":"text","outputData":{"text":"[07:24:51][INFO]  1. 指紋は、構造の特徴を固定長の 0 と 1 の列にしたもの。同じ分子は表記が違っても同じ指紋になる。\n","truncated":false}}
%---
%[output:21a39fd6]
%   data: {"dataType":"text","outputData":{"text":"[07:24:51][INFO]  2. 折り畳みで衝突が起き、ON ビット数は元の特徴の数より少なくなりうる。衝突は数えられる。\n","truncated":false}}
%---
%[output:835fb7b0]
%   data: {"dataType":"text","outputData":{"text":"[07:24:51][INFO]  3. 指紋は似ているかの目安で、同一性の証明ではない。短くするほど衝突は増える。\n","truncated":false}}
%---
%[output:1405c983]
%   data: {"dataType":"text","outputData":{"text":"[07:24:51][INFO]  4. MACCS は長さ 167 で 0 番は使われない。数は資料によって違うので、自分で確かめる。\n","truncated":false}}
%---
