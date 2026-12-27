%[text] # C01: 押収品スクリーニング -- 構造の類似で候補を絞り込む
%[text] **化学での問い:** 押収された未知の物質を、参照データベース（DB）と照合したい。「似ている」構造を探せば、薬なのか日用品なのかの見当は付くのか？
%[text] **計算機での表現:** 構造 -\> フィンガープリント（0/1 のベクトル） -\> Tanimoto 係数（0〜1）
%[text] **検算の考え方:** 問い合わせる物質が DB の中にあれば、T=1.0 になるのは当たり前で、検証にならない。そこで DB から 1 件ずつ外し、残りに問い合わせて、1 位が正しい区分かを数える。
%[text] 【重要】構造の類似は「同定」ではない。法廷での同定には、保持時間・精密質量・MS/MS が要る。この教材が示すのは「候補の絞り込み」までである。
%[text] **前提:** 追加ツールボックス不要（MATLAB 単独で実行できる）
%[text] **使う素の RDKit 呼び出し:** docs/cookbook.md の §2（SMILES）・§4（MACCS）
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
logSection("C01", "セクション 0: セットアップ", "Stories L2"); %[output:20598c91]
emk.setup.initPython(); %[output:765f7e90]
logInfo("C01: セットアップ完了"); %[output:6d0d37ed]
%%
%[text] ## セクション 1: 参照 DB を読み、SMILES を検査する
logSection("C01", "セクション 1: 参照 DB の読み込みと検査", "Stories L2"); %[output:67709257]
%[text] **化学での意味:** DB の 1 行 = 1 つの既知物質（名前、構造、薬か否か）。
%[text] **計算機での表現:** table。SMILES は文字列で、分子オブジェクトに変えて初めて計算できる。
%[text] **罠:** 不正な SMILES は RDKit では例外にならず None が返る（cookbook §1）。`emk.mol.isValid` が、それを真偽値にして返す。
DB_FILE = "data/list/forensic_challenge.csv";
db = readtable(DB_FILE, "TextType", "string");
db.is_drug = double(db.is_drug);
nDb = height(db);
logInfo("参照 DB: %d 件（薬 %d、薬でない %d）", nDb, sum(db.is_drug == 1), sum(db.is_drug == 0)); %[output:3a36a84c]
valid = arrayfun(@(s) emk.mol.isValid(s), db.SMILES);
logInfo("検算 1: 不正な SMILES は %d 件", sum(~valid)); %[output:99708fc8]
if any(~valid)
    error("c01:invalidSmiles", "DB に不正な SMILES がある: %s", strjoin(db.ID(~valid), ", "));
end
%%
%[text] ## セクション 2: 同じ構造の重複を探す（正規 SMILES）
logSection("C01", "セクション 2: 重複の検出", "Stories L2"); %[output:252d14f5]
%[text] **化学での意味:** 同じ分子は、書き方が違っても同じ分子である。
%[text] **計算機での表現:** 正規 SMILES（canonical SMILES）に直すと、同じ分子は同じ文字列になる。
%[text] **検算:** 重複があると、「1 件外して問い合わせる」検証で、自分の分身が 1 位に出てしまう。
mols = cell(1, nDb);
canon = strings(nDb, 1);
for i = 1:nDb
    mols{i} = emk.mol.fromSmiles(db.SMILES(i));
    canon(i) = string(py.rdkit.Chem.MolToSmiles(mols{i}));
end
[~, ~, g] = unique(canon);
dupGroups = find(accumarray(g, 1) > 1)';
for k = dupGroups %[output:group:901ae5ca]
    rows = find(g == k)';
    for r = rows
        logWarn("重複: %s  %s  is_drug=%d", db.ID(r), db.Name(r), db.is_drug(r)); %[output:5185a1fd]
    end
end %[output:group:901ae5ca]
logInfo("検算 2: 重複する構造のグループは %d 個", numel(dupGroups)); %[output:759bed7e]
%[text] **気づき:** 同じ物質（カフェイン）に「薬」と「薬でない」の 2 つの区分が付いている。
%[text] 「薬か否か」は物質の性質ではなく、用途のラベルである。分類の正解として使うときは注意が要る。
%%
%[text] ## セクション 3: 2 種類のフィンガープリントと類似度行列
logSection("C01", "セクション 3: フィンガープリントと類似度", "Stories L2"); %[output:5a388e5d]
%[text] **化学での意味:** 「どの部分構造を持つか」の一覧表。
%[text] **計算機での表現:** 0/1 のベクトル。作り方で意味が変わる。
%[text] - ECFP4: 各原子の周囲 2 結合の環境をハッシュ化（2048 ビット）。細かい。
%[text] - MACCS: あらかじめ決めた 166 個の部分構造の有無。粗い。 \
%[text] 類似度 Tanimoto = 共通の ON ビット数 / どちらかが ON のビット数（0〜1）。
fpEcfp = cell(1, nDb);
fpMaccs = cell(1, nDb);
for i = 1:nDb
    fpEcfp{i} = emk.fingerprint.morgan(mols{i}, Radius=2, NBits=2048);
    fpMaccs{i} = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(mols{i});
end
S = struct();
S.ECFP4 = emk.similarity.matrix(fpEcfp);
S.MACCS = emk.similarity.matrix(fpMaccs);
for name = ["ECFP4", "MACCS"]
    M = S.(name);
    if ~all(abs(diag(M) - 1) < 1e-12) || max(abs(M - M.'), [], "all") > 1e-12
        error("c01:badMatrix", "%s: 類似度行列の対角が 1 でない、または対称でない", name);
    end
end
logInfo("検算 3: 対角 = 1、行列は対称（両方の指紋）"); %[output:238aa8eb]
%%
%[text] ## セクション 4: 1 件ずつ外して問い合わせる（検算の本体）
logSection("C01", "セクション 4: 1 件ずつ外して問い合わせる", "Stories L2"); %[output:2ea4284a]
%[text] **手順:** i 番目を「未知」とし、自分自身と同じ構造（重複）を除いた残りから、最も似た 1 件を探す。
%[text] その 1 位の区分（is\_drug）が、未知の区分と一致したかを数える。
sameStructure = (g == g.');          % 自分自身と重複を除くためのマスク
fpNames = ["ECFP4", "MACCS"];
topT = struct();
agree = struct();
for name = fpNames %[output:group:49744f20]
    M = S.(name);
    M(sameStructure) = -Inf;
    [t, j] = max(M, [], 2);
    topT.(name) = t;
    agree.(name) = db.is_drug(j) == db.is_drug;
    logInfo("%-6s  1 位の区分が一致: %d / %d (%.0f%%)   1 位の T の中央値 %.2f", ... %[output:3e69e546]
        name, sum(agree.(name)), nDb, 100 * mean(agree.(name)), median(t)); %[output:3e69e546]
end %[output:group:49744f20]
%[text] **注:** 偶然の水準は「多数派に常に賭ける」場合の割合 = max(薬の割合, 薬でない割合)。
base = max(mean(db.is_drug == 1), mean(db.is_drug == 0));
logInfo("検算 4: 常に多数派と答えた場合の一致率は %.0f%%（これを超えて初めて意味がある）", 100 * base); %[output:75c17382]
%[text] 件数が 55 件と少ないので、一致率には大きな幅がある（Wilson の 95% 区間）。
%[text] Wilson の区間は、成功率の信頼区間を件数が少ないときでも妥当に出す方法で、単純な「割合 ± 1.96 \* 標準誤差」より端（0% や 100% 付近）での当てはまりがよい。
z = 1.96;
for name = fpNames %[output:group:2d628afa]
    p = mean(agree.(name));
    ctr = (p + z^2 / (2 * nDb)) / (1 + z^2 / nDb);
    hw = z * sqrt(p * (1 - p) / nDb + z^2 / (4 * nDb^2)) / (1 + z^2 / nDb);
    logInfo("%-6s  一致率の 95%% 区間: %.0f%% 〜 %.0f%%", name, 100 * (ctr - hw), 100 * (ctr + hw)); %[output:50ec7fcf]
end %[output:group:2d628afa]
%[text] **読み方:** 2 つの区間は大きく重なる。この件数では「MACCS のほうが良い」とは言い切れない。ECFP4 の区間の下端は、偶然の水準に近い。
figure("Name", "C01 1 位の Tanimoto の分布"); %[output:8e59ba0d]
tiledlayout(1, 2); %[output:8e59ba0d]
for name = fpNames %[output:group:5f0b5c93]
    nexttile; %[output:8e59ba0d]
    histogram(topT.(name), 0:0.1:1);
    title(name + "  (中央値 " + string(round(median(topT.(name)), 2)) + ")");
    xlabel("1 位の Tanimoto"); ylabel("件数");
end %[output:group:5f0b5c93]
%%
%[text] ## セクション 5: しきい値 -- 「高類似」の線は指紋ごとに違う
logSection("C01", "セクション 5: しきい値と一致率", "Stories L2"); %[output:0dc9c2da]
%[text] 「T \>= 0.85 なら高類似」という目安は、指紋によって意味が変わる。この DB では 1 位の T の中央値が
%[text] ECFP4 で 0.25、MACCS で 0.60 と違う（セクション 4）ので、同じ値を使えない。
%[text] 同じ物質の集まりでも、指紋が違うと T の分布が違う（セクション 4 の図）。
%[text] しきい値以上だけを「候補あり」と答えるとき、答える件数と一致率はこう変わる。
thr = [0.3 0.5 0.7 0.85];
rows = [];
for name = fpNames
    for th = thr
        sel = topT.(name) >= th;
        n = sum(sel);
        if n > 0, rate = mean(agree.(name)(sel)); else, rate = NaN; end
        rows = [rows; table(name, th, n, rate, ...
            VariableNames=["Fingerprint", "Threshold", "Answered", "AgreeRate"])]; %#ok<AGROW>
    end
end
disp(rows); %[output:14642baa]
%[text] **読み方:** Answered = しきい値を超えて答えた件数。AgreeRate = そのうち区分が合った割合。
%[text] しきい値を上げると答える件数が減る。値の決め方は目的（見逃したくないか、誤報を避けたいか）による。
%%
%[text] ## セクション 6: DB にない物質を問い合わせる（限界）
logSection("C01", "セクション 6: DB にない物質", "Stories L2"); %[output:7f3195ae]
%[text] 押収品が DB に無い物質なら、最も似た 1 件は「似て非なる物」でしかない。
%[text] ここでは、DB に無いことを検算したうえで、ナプロキセンを問い合わせる。
QUERY_SMILES = "COc1ccc2cc(ccc2c1)C(C)C(=O)O";   % ナプロキセン
qMol = emk.mol.fromSmiles(QUERY_SMILES);
qCanon = string(py.rdkit.Chem.MolToSmiles(qMol));
if any(canon == qCanon)
    error("c01:queryInDb", "問い合わせ物質が DB の中にある。別の物質を選ぶこと");
end
logInfo("検算 5: 問い合わせ物質は DB にない"); %[output:969a2dd8]
qFp.ECFP4 = emk.fingerprint.morgan(qMol, Radius=2, NBits=2048);
qFp.MACCS = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(qMol);
dbFp.ECFP4 = fpEcfp;
dbFp.MACCS = fpMaccs;
for name = fpNames %[output:group:09193b33]
    t = zeros(nDb, 1);
    for i = 1:nDb
        t(i) = double(py.rdkit.DataStructs.TanimotoSimilarity(qFp.(name), dbFp.(name){i}));
    end
    [ts, order] = sort(t, "descend");
    top3 = order(1:3);
    logInfo("%s の上位 3 件:", name); %[output:0a4f3745] %[output:3bdd5c02]
    for k = 1:3
        logInfo("  %d. %-18s T=%.2f  is_drug=%d", k, db.Name(top3(k)), ts(k), db.is_drug(top3(k))); %[output:42981a7e] %[output:25497686]
    end
end %[output:group:09193b33]
%[text] **読み方:** T が低ければ「DB に近い物質が無い」という答えである。
%[text] 1 位の名前をそのまま「正体」と読んではいけない。
%%
%[text] ## セクション 7: まとめ
logSection("C01", "セクション 7: まとめ", "Stories L2"); %[output:4dae4db1]
logInfo("1. 構造の類似は同定ではなく、候補の絞り込み。確定には保持時間・精密質量・MS/MS が要る。"); %[output:19175268]
logInfo("2. 問い合わせ物質が DB にあると T=1.0 は当たり前。1 件ずつ外す検算で初めて性能が見える。"); %[output:26628eba]
logInfo("3. 「高類似」のしきい値は指紋の種類で変わる。ECFP4 と MACCS で同じ値を使わない。"); %[output:3aa9f632]
logInfo("4. 同じ構造の重複と、ラベルの矛盾（薬か否か）は、正規 SMILES で検算すれば見つかる。"); %[output:96a17a21]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:20598c91]
%   data: {"dataType":"text","outputData":{"text":"[07:29:54][INFO]  --- C01 | セクション 0: セットアップ  [Stories L2] ---\n","truncated":false}}
%---
%[output:765f7e90]
%   data: {"dataType":"text","outputData":{"text":"[07:29:54][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:6d0d37ed]
%   data: {"dataType":"text","outputData":{"text":"[07:29:54][INFO]  C01: セットアップ完了\n","truncated":false}}
%---
%[output:67709257]
%   data: {"dataType":"text","outputData":{"text":"[07:29:54][INFO]  --- C01 | セクション 1: 参照 DB の読み込みと検査  [Stories L2] ---\n","truncated":false}}
%---
%[output:3a36a84c]
%   data: {"dataType":"text","outputData":{"text":"[07:29:54][INFO]  参照 DB: 55 件（薬 25、薬でない 30）\n","truncated":false}}
%---
%[output:99708fc8]
%   data: {"dataType":"text","outputData":{"text":"[07:29:56][INFO]  検算 1: 不正な SMILES は 0 件\n","truncated":false}}
%---
%[output:252d14f5]
%   data: {"dataType":"text","outputData":{"text":"[07:29:56][INFO]  --- C01 | セクション 2: 重複の検出  [Stories L2] ---\n","truncated":false}}
%---
%[output:5185a1fd]
%   data: {"dataType":"text","outputData":{"text":"[07:30:00][WARN]  重複: FC017  CAFFEINE  is_drug=1\n[07:30:00][WARN]  重複: FC054  caffeine  is_drug=0\n","truncated":false}}
%---
%[output:759bed7e]
%   data: {"dataType":"text","outputData":{"text":"[07:30:00][INFO]  検算 2: 重複する構造のグループは 1 個\n","truncated":false}}
%---
%[output:5a388e5d]
%   data: {"dataType":"text","outputData":{"text":"[07:30:00][INFO]  --- C01 | セクション 3: フィンガープリントと類似度  [Stories L2] ---\n","truncated":false}}
%---
%[output:238aa8eb]
%   data: {"dataType":"text","outputData":{"text":"[07:30:11][INFO]  検算 3: 対角 = 1、行列は対称（両方の指紋）\n","truncated":false}}
%---
%[output:2ea4284a]
%   data: {"dataType":"text","outputData":{"text":"[07:30:11][INFO]  --- C01 | セクション 4: 1 件ずつ外して問い合わせる  [Stories L2] ---\n","truncated":false}}
%---
%[output:3e69e546]
%   data: {"dataType":"text","outputData":{"text":"[07:30:11][INFO]  ECFP4   1 位の区分が一致: 40 \/ 55 (73%)   1 位の T の中央値 0.25\n[07:30:11][INFO]  MACCS   1 位の区分が一致: 46 \/ 55 (84%)   1 位の T の中央値 0.60\n","truncated":false}}
%---
%[output:75c17382]
%   data: {"dataType":"text","outputData":{"text":"[07:30:11][INFO]  検算 4: 常に多数派と答えた場合の一致率は 55%（これを超えて初めて意味がある）\n","truncated":false}}
%---
%[output:50ec7fcf]
%   data: {"dataType":"text","outputData":{"text":"[07:30:11][INFO]  ECFP4   一致率の 95% 区間: 60% 〜 83%\n[07:30:11][INFO]  MACCS   一致率の 95% 区間: 72% 〜 91%\n","truncated":false}}
%---
%[output:8e59ba0d]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aezdva7dxvofYCLX4FLVduFOgCsZMLAr34EAA5KbFAFcpBBiQMgtxFClMjfgTleQOoWKVOlSqNpNqnRpE\/309+iMKS4uLi6uxSH5HPj1fPFj5hmSfvc5Ptr\/7v\/5DwECBAgQIEBgYwL\/rvMfAgQIECBA4EIBh68tIIFZewfcnwABAgQIELhYQAJzMZkTCBAgsL6AGRA4uoAE5uhPgPUTIECAAIENCkhgNrhppkxgfQEzIECAwLoCEph1\/d2dAAECBAgQmCEggZmB5pT1BcyAAAECBI4tIIE59v5bPQECBAgQ2KSABGbWtjmJAAECBAgQWFNAArOmvnsTIECAAIEjCSy4VgnMgpguRYAAAQIECNxHQAJzH2d3IUCAAIH1BcxgRwISmB1tpqUQIECAAIGjCEhgjrLT1kmAwPoCZkCAwGICEpjFKF2IAAECBAgQuJeABOZe0u5DYH0BMyBAgMBuBCQwG9vKh4eHrh\/1Euqxuj\/1eqzU058o7VKmrx8Z6\/eNtc8df268f+0px5djUp6K\/nXrdjmn7qvrQ+Olr5Tl+LRLXUlgCYFTz9RQf\/oSQ\/dNf4lLx8t5pRw6\/1Rfzjk1lv5z4zmmjinHl2NSnor6mv16OaffX9pD4+kr48rbCUhgbmd7syt\/+vSpq6PcKC9N3Z92GStlPZ566U+Zdon+uf12jr8kcv5DL\/nK+af6M5aox4fa6SuRYzP\/tFOWGGqnrx\/l\/JyX+iXjOadE\/zxtAksK9J\/NfvvcvXJ8eVZTpl2fk3b6S6RdxlMv\/aVMXxm\/pMx5\/cj5\/b60018i7RLpK\/WUadeRvswzfSlLDLXT149yfs5L\/dLx\/vHaywpIYJb1XO1qebnyktUTSDv9dd+96rlv7l\/fL+06Mla3U09fP9KfSH\/KROpjkftnvC5LPf33iMzz3ve8x7rco32BPHd5\/hKplxmnnr7STpl2+lNPmXbqJdJOf2n3y4z3+4bauUb\/2LTryHl1O\/X09SP9ifSnTKQ+Frl\/xuuy1NN\/bdRzSH3Ja187t72ef6QEZq97OLquvEijB+xkcOxjEYPEtUsdu0bun7j2Hs4ncE4gz2F51lKmfe6cc+PnrlHGU+ae567XwvjYPLOOxBLzzH0SS1zLNS4TkMBc5tXE0XlZSlw6oXJeyv656StRv9zpq9v981poj80v80\/ccp65f+LW97nlGlybwBSB8pznWU9MOWeNYzLPU\/fNvBOnxi\/pz30SS13vknvf79g27ySBaXNfRmeVl6XE6IGfB\/svVTkv5efhf\/yVvhL\/GFiokbnUkcvW7dTTl0g9MbWe407F0mvKvHLNcr+6XvqUBNYSyPOZe6dMlHrKU1GOmzqeZ77EuXNPXTP9ObeOU311\/9R6jjsVZe6nxvVvQ0ACs419Wn2W+chkEqVM\/ZIoH4y6zPl1u9SH+ktfKcuxKdN3r8j6+\/dM373u7z4EIpBnMM9dyrT7kf46+uNz27nn3HP759XzK\/UcU+p1OdRf+krZPz79Yt8CEpid7G9e3v7HJe30X7vEXCOR65Qy9bHIcbn\/2DFTx3KdXC\/Hp0w79amR4xNTjz91XK6R+58a7\/dfenz\/fG0CSwvk+c1zWV837fSnL2XaqZdIO\/2lPbfMNXKtuefX5+U6uV76Uqad+tTI8Ympx196XK6deV16nuMvE5DAXObVxNF5Oeook8oLU\/enXca2WmY9\/XWknf4pa8qxdYydk+Ny3UTq5di063raidKXY9NOpF76lXsRaHMdc5+1nJdntUTa9QrTLmMp0y7jqaevjvSV8XuUuXf\/nmmnf8r9c2wdY+fkuFw3kXo5Nu3U05d6IvX0ifsJSGDuZ73InfKS9KO+cD1W96eesZRDMTZWjp9yTDk2ZY7Pi536pZHzErnG0Lnpz3hiaDx9GRuKjJ2KXDdRj5d2yjr6x2Ss9OW+dbv0KwlcI3Dqmar763q5V78v7RLlmLosYynr\/tTTV0f6pkbOy7sx9fj6uJyXyDXq\/lJPf8YTpa9fZmwo+sfV7Vw30e8r7YwlSjvXr9ulX7m8wKESmDxYiZox7TrqMfXrBcZe5HNjY+OZWcYTqSf69bSHIsfeOnLfpe7hOssIlPe8vlrpK2U9pn4bgbF349zY2Hhmm\/FE6ol+Pe2hyLFLRa6\/1LVcZ1zgMAlMPlB5sBKp1yzpK1H3qxMgsA+BvPPlHU+9XlXpT1n3qxMg0LbAYRKYsW3IBy0xdsxxx6ycwL4F8u4n9r1KqyOwP4HDJDBjP11lLHHqI\/b09NQJBlt+Bvb36bpsRXm\/T52RsYT33zu+5Xd8bO6nnv2t9zefwCwNnI9UPlblunW99NVlHoq3b992j4+PgsFmn4FXr159ScLrZ\/uIde+\/79gRv+V7ff8PlcD0P175gKcv5alIAvPx48fu3bt33V9\/\/fVNvHnz5supp8aHztH3L0d+\/7KY+1ycM8x4nuEvD+qB\/5Z3vf8DS\/rGSLz\/1z+fY891ns34+37Odx4x\/PLPq4zv9f0\/VAKTFyUfrETqiXzQ0k6knr6hePHiRffTTz99Ey9fvuzygKQcGtf3rVltEjd+40a111D9nGGe3aFn+oh9ec8TZe1559NOpF76+2UM59gPnaPvX8\/7uWeX1b+sTlmcM8yz23+e99I+VAKTD1SJegOH+urxsfqzZ8++JDBjxxg7LcDvtM3UEYbTpMp7nrI+I+1E3Te1zn5EasIQvwlIZw45suGhEpgzz4FhAgQIECBAYCMCEpiNbJRpEiBwkYCDCRDYuYAEZucbbHkECBAgQGCPAhKYPe6qNa0vYAYECBAgcFMBCcxNeV2cAAECBAgQuIWABOYWqutf0wwIECBAgMCuBSQwu95eiyNAgAABAvsUuE0Cs08rqyJAgAABAgQaEZDANLIRpkGAAAECBAhMF5DATLdyJAECBAgQINCIgASmkY0wDQIECKwvYAYEtiMggdnOXpkpAQIECBAg8LeABOZvCAUBAusLmAEBAgSmCkhgpko5jgABAgQIEGhGQALTzFaYyPoCZkCAAAECWxGQwGxlp8yTAAECBAgQ+CoggflKsX7FDAgQIECAAIFpAhKYaU6OIkCAAAECBBoSqBKYhmZlKgQIECBAgACBEQEJzAiOIQIECBAgcFbAAasISGBWYXdTAgQIECBA4BoBCcw1es4lQIDA+gJmQOCQAhKYQ267RRMgQIAAgW0LSGC2vX9mT2B9ATMgQIDACgISmBXQ3ZIAAQIECBC4TkACc52fs9cXMAMCBAgQOKCABOaAm27JBAgQIEBg6wISmGt3sIHzn56eumuigSWYAgECBAgQuEhAAnMRV3sHJ3F5+\/Zt9\/j4ODtevXr1JQFqb3VmRIAAAQJ7Fbh2XRKYawVXPj8JzMePH7sff\/2j+\/n3Py+OH375rcv5Ky\/D7QkQIECAwEUCEpiLuNo9+LuH592s+P55u4syMwIECNxMwIW3LiCB2foOmj8BAgQIEDiggATmgJtuyQQIrC9gBgQIXCcggbnOz9kECBAgQIDACgISmBXQ3ZLA+gJmQIAAgW0LSGC2vX9mT4AAAQIEDikggTnktq+\/aDMgQIAAAQLXCEhgrtFzLgECBAgQILCKwEETmFWs3ZQAAQIEegL5wzivjd4lNQ8iIIE5yEZbJgECBFoTSOJy7a9Cya9R8etQ7rizDd1KAtPQZpgKAQIEjiSQBCa\/ymTur0LJr0\/x61CO9MT8c60SmH96aBEgQIDAnQUu+DUo3\/7KFL8O5c671c7tJDDt7IWZECBAgAABAhMFJDAToRxGgACBDgEBAs0ISGCa2QoTIUCAAAECBKYKSGCmSjmOwPoCZkCAAAECfwscKoF5eHjoEn+v\/WuRvhJfO1UIENiVwKl3vPSn3NWCLYbAzgUOk8Dk4\/Tp06cukXrZ19TTVyLtMqbsCWgS2KhA3uuhd7zuz3jaG12iaRM4nMBhEphrdzZ\/XsG113A+gXsLeG6XEee4jKOr3Fdg78\/tlhKYq3Y+P11dc4HXr19379+\/v+YSziVwd4EPHz50eXbvfuPGbuj9b2xDTOcuAnt\/\/w+TwJSnJf8V8ZyP2bt377qXL1+WyygJbEIgz+ybN282Mdd7TNL7fw9l92hF4F\/vfyszWnYeh0pg5n68Qv7ixYvu2bNnqQoCmxHIM5tndzMTvuFEvf83xHXpJgX2\/v4fKoHJE5aPWCL1RP7bmLRLpJ1+QYDA\/gTKe15Wlve99KVMu4wplxNwJQK3EDhUApOPU4kas\/SlrPvVCRDYj0De7xL1qkpfyrpfnQCBtgUOlcC0vRVmR4DAbQRclQCBPQpIYPa4q9ZEgAABAgR2LiCB2fkGW976AmZAgAABAssLSGCWN3VFAgQIECBA4MYCEpgbA69\/eTMgQIAAAQL7E5DA7G9PrYgAAQIECOxe4OYJzO4FLZAAAQIECBC4u4AE5u7kbkiAAAECBM4KOOCMgATmDJBhAgQIECBAoD0BCUx7e2JGBAgQWF\/ADAg0LiCBaXyDTI8AAQIECBD4VkAC862JHgIE1hcwAwIECIwKSGBGeQwSIECAAAECLQpIYFrcFXNaX8AMCBAgQKBpAQlM09tjcgQIECBAgMCQgARmSGX9PjMgQIAAAQIERgQkMCM4hggQIECAAIE2BYYTmDbnalYECBAgQIAAgS8CEpgvDP5GgAABAgSuF3CF+wlIYO5n7U4ECBAgQIDAQgISmIUgXYYAAQLrC5gBgeMISGCOs9dWSoAAAQIEdiMggdnNVloIgfUFzIAAAQL3EpDA3EvafQgQIECAAIHFBCQwi1G60PoCZkCAAAECRxGQwBxlp62TAAECBAjsSEACs+BmuhQBAgQIECBwHwEJzH2c3YUAAQIECBAYFpjVK4GZxeYkAgQIECBAYE0BCcya+u5NgAABAusLmMEmBSQwm9w2kyZAgAABAscWkMAce\/+tngCB9QXMgACBGQISmBloTiFAgAABAgTWFZDArOvv7gTWFzADAgQIbFBAArPBTTNlAgQIECBwdAEJzNGfgPXXbwYECBAgQOBiAQnMxWROIECAAAECBNYWkMCsvQPuT4AAAQIECFwsIIG5mMwJBAgQIECAwNoCEpi1d8D9CRAgQIAAgYsFJDAXkzmBAAECBNYXMIOjC0hgjv4EWD8BAgQIENiggARmg5tmygQIrC9gBgQIrCsggVnX390JECBAgACBGQISmBloTiGwvoAZECBA4NgCEphj77\/VEyBAgACBTQocKoF5eHj4ZpPSV8c3B+gYFNBJYGsCec\/7c05fHf1xbQIE2hU4TAKTj9Spbfj06VNX4tQx+gkQ2K6A93+7e2fmBE4JbDSBObWc0\/1JUE6N5uOWODWe\/qenpxSCwKYEPLf\/tl3e\/39z2PPf86zPjb26xGOva8u6DpPAZLGnIh+3xFgS8\/r16+79+\/enLqGfQJMCHz586PLsNjm5RiaVdz\/h\/W9kQ2ZOI8\/54+NjNydevXrVFPBN7gAAEABJREFU7fEf9oPv\/0zfFk87fAKTD9eUjXn37l338uXLKYc6hkAzAnlm37x508x8WpuI97+1HZk\/nx9\/\/aP7+fc\/L44ffvmt+\/jx4\/wbN3zm3t\/\/wycwYz911c\/lixcvumfPntVd6gSaF8gzm2e3+YmuNEHv\/93hb3bD7x6ed7Pi++c3m9PaF977+3\/4BCY\/geUjlkh97QfO\/QkQuJ9A3vm8+4nU73dndyJA4FqBQyUwpz5Q6U9ci+l8AgTaFfjyjg9ML\/2JgSFdBAg0LHCoBKbhfTA1AgQIECBA4AIBCcwFWA4lcKWA0wkQIEBgIQEJzEKQLkOAAAECBAjcT0ACcz\/r9e9kBgQIECBAYCcCEpidbKRlECBAgACBIwncM4E5kqu1EiBAgAABAjcUkMDcENelCRAgQIDA9QKuMCQggRlS0UeAAAECBAg0LSCBaXp7TI4AAQLrC5gBgRYFJDAt7oo5ESBAgAABAqMCm0xg8ntLxlZ1bnzsXGMECLQm8M\/5nHu\/z43\/82paBAhsVWCTCUyw85GqI32J9Pm9JpEQBPYrkPe8jrLS9Hn\/i4aSwL4FNpvA5CNVRz5cifTte8us7t4C7teeQN7zOvLuJ9LX3mzNiACBWwhsKoHJByoRiJR15MOVSF\/GBQEC+xLIu53IqlLWkXc\/kb6MCwIE9i+wqQQmH6gS2ZpST5l2IvV9fcSyKkGAQN7tEtEo9ZRpJ1L3\/kdCENi\/wKYSmHo78qEq7f4Hqx4rxygJENiPQP2Oe\/\/3s69WQuASgbMJzCUXu\/Wx5UPVL3Pf9CVKPaUgQGA\/Av33u7SzwtQTpZ5SECCwb4FNJTD1T13ZlrqdeiIfsZQZFwQI7Eeg\/17X7dQT3v\/97PcOVmIJNxbYVAKTj1MiJikTqQsCBPYvkPc9kZWmTKQuCBA4psCmEpj8hJXIVqVMlI9YykTdl+MEAQL7EMi7nchqUibyzqedMlH3pf\/QYfEEdi6wqQQmH6h6P9LOByt9KROpCwIE9ieQ971eVdrlnU+ZqMfVCRDYt8CmEpjygTpVlq0q46WtJEDg7gKL37C816fKcsMyXtpKAgT2KbCpBObUFuQnsVNj+gkQ2LeA93\/f+2t1BE4JbDaB8dE6taX6vwj4264FvP+73l6LIzBJYLMJzKTVOYgAAQIECBDYpcCmEpj81FUiuzFUr\/tyzErhtgQILCxQ3u2UuXTKRF1PO5E+QYDAvgU2lcDkX84rkW0Zqtd9OUbcXuDp6am7Jm4\/Q3fYg0B5t1NmPSkTdT3tRPoEAQJbFJg+500lMFlWfrpKpC7WF0ji8vbt2+7x8XF2vHr16ksCtP5qzKB1gbz7idbnaX4ECNxeYHMJTH66Styexh2mCCSB+fjxY\/fjr390P\/\/+58Xxwy+\/dTl\/yr0cQyDvfoIEgVsJuO52BDaXwBTafMT8JFY01i+\/e3jezYrvn68\/eTPYnID3f3NbZsIEFhfYVAKThCVRFPIRS72UqQsCBPYpkHc\/UVZX3vtSlv5tl2ZPgMBUgU0lMPlQJfIROxdTARxHgMA2BPLuJ869+xnfxorMkgCBawQ2lcCUheYjlkg75VBkTBAgcJnAFo4u73vmWur9MmOCAIF9C2wygSlbko9WqSsJEDiWgPf\/WPtttQT6AptOYPqL0d66gPkTIECAAIFpAhKYaU6OIkCAAAECBBoSkMBUm6FKgAABAgQIbENAArONfTJLAgQIECDQqsAq85LArMLupgQIECBAgMA1AhKYa\/ScS4AAAQLrC5jBIQUkMIfcdosmQIAAAQLbFpDAbHv\/zJ4AgfUFzIAAgRUEJDAroLslAQIECBAgcJ2ABOY6P2cTWF\/ADAgQIHBAAQnMATfdkgkQIECAwNYFDpXAnPottekvsfUNXWH+bklgEwJ5x4cmmv4SQ+P6CBBoU+AwCUw+UENbkP78UrgSaQ8dp48Age0KnHqv01\/e\/ZRpb3eVZk7gWALbT2Am7lc+ThMPdRgBAjsT8P7vbEMth8BngcMkMJ\/XetVfT09PV53vZAJrCHhul1HnuIyjq9xX4Nxze9\/ZLH83CcxE09evX3fv37+feLTDCLQh8OHDhy7Pbhuz2e4sYuj93+7+HXXme3\/\/JTATn+x37951L1++nHi0wwi0IZBn9s2bN21MZsOz8P7fYvNc89YCe3\/\/D5\/A5H8bz7+4VyLtoYfqxYsX3bNnz4aG9BFoViDPbJ7dZie48sTyvpd3P2XaQ1OKYSyHxvQRaFUgz2ye3Vbnd+28DpXAnPo4pb\/EtaDOJ0CgTYG84\/XMSj39JUqfkgCB9gUOlcC0vx1mSIAAAQIECEwRkMBMUXIMgcUFXJAAAQIErhGQwFyj51wCBAgQIEBgFQEJzCrs69\/UDAgQIECAwJYFJDBb3j1zJ0CAAAECBxVYKYE5qLZlEyBAgAABAosISGAWYbzuIvnjnufGdXd2NgECBAhsSsBkvwpIYL5SrFNJ4vIf\/uN\/6h4fH2dF\/ojzdWburgQIECBAYD0BCcx69l\/unATmf\/3P\/9H9+Osf3c+\/\/3lx\/PDLb1+u428ECBC4g4BbEGhGQALTyFZ89\/C8mxXfP29kBaZBgAABAgTuJyCBuZ+1OxEgcK2A8wkQIPC3gATmbwgFAQIECBAgsB0BCcx29spM1xcwAwIECBBoREAC08hGmAYBAgQIECAwXUACM91q\/SPNgAABAgQIEPgiIIH5wuBvBAgQIECAwJYELklgtrQucyVAgAABAgR2LCCB2fHmWhoBAgQItCBgDrcQkMDcQtU1CRAgQIAAgZsKSGBuyuviBAgQWF\/ADAjsUUACs8ddtSYCBAgQILBzAQnMzjfY8gisL2AGBAgQWF5AArO8qSsSIECAAAECNxaQwNwY2OXXFzADAgQIENifgARmf3tqRQQIECBAYPcCEpibb7EbECBAgAABAksLSGCWFnU9AgQIECBA4HqBM1eQwJwBOsrw09NTNyeO4mOdBAgQINCWgASmrf1YbTavX7\/uHh8fL46ct9qk3ZgAAQK3E3DlxgUkMI1v0L2m9+Ovf3Q\/\/\/7nxfHDL7\/da4ruQ4AAAQIEvgpIYL5SHLvy3cPzblZ8\/\/zYcFZP4FYCrkuAwKiABGaUxyABAgQIECDQooAEpsVdMScC6wuYAQECBJoWkMA0vT0mR4AAAQIECAwJSGCGVPStL2AGBAgQIEBgREACM4JjiAABAgQIEGhTQAIzvC96CRAgQIAAgYYFJDANb46pESBAgACBbQncb7YSmPtZuxMBAgQIECCwkIAEZiFIlyFAgACB9QXM4DgCEpjj7LWVEiBAgACB3QhIYHazlRZCgMD6AmZAgMC9BCQw95J2HwIECBAgQGAxAQnMYpQuRGB9ATMgQIDAUQQkMEfZaeskQIAAAQI7EpDA7Ggz11+KGRAgQIAAgfsIHD6BeXh46Oq4D7u7ECDQgkD97qfewpzMgQCBaQK7SmCmLfnboz59+tSV+HZUDwECexYo737KPa\/T2gjsTUAC83lH85NX4nPVXwQIHEwg737iYMu2XAK1wCbrEpjP25afvBJjH7Gnp6fPR\/qLwLYEPLfn9yvvfsL7f95q6Ig8Y3Nj6Hpr9c1dwxLn3WrNmdutrt3CdQ+fwOTDNWUjXr9+3b1\/\/37KoY4h0IzAhw8fujy7zUyosYl4\/6\/bkPwD8u3bt93j4+Os+PpsXjeNRc7OXOau49rzXr161cVykYVUF9n7+3\/4BGbsp67qOejevXvXvXz5su5SJ9C8QJ7ZN2\/eND\/PtSbo\/b9OPv\/Q\/fjxY\/fjr390P\/\/+58Xxwy+\/XTeBBc++dg3XnB\/DBZfy9VJ7f\/8Pn8DkJ7B8xBKpf935XuXFixfds2fPer2aBNoWyDObZ7ftWa43u7zzDw8PX\/6fiKmfmkkMY3lq\/Oj93z0872bF98+boZs1\/6z77zVce\/4tIPLM5tm9xbVbuObhE5hsQj5cidQFAQLHEsi7nzjWqq2WwPYFJDDb30Mr2LqA+RMgQIDAxQISmIvJnECAAAECBAisLSCBWXsH1r+\/GRAgQIAAgc0JSGA2t2UmTIAAAQIECKyfwNgDAgQIECBAgMCFAhKYC8EcToAAAQIEWhA4+hwkMEd\/AqyfAAECBAhsUEACs8FNM2UCBAisL2AGBNYVkMCs6+\/uBAgQIECAwAwBCcwMNKcQILC+gBkQIHBsAQnMsfff6gkQIECAwCYFJDCb3DaTXl\/ADAgQIEBgTQEJzJr67k2AAAECBAjMEpDAzGJb\/yQzIECAAAECRxaQwBx5962dAAECBAhsVGBmArPR1Zo2AQIECBAgsAsBCcwutnH7i3h6euquie0LWAEBAocQOLFI378TMCPdEpgRHEP3E3j9+nX3+Pg4O169evUlAbrfjN2JAAECywlc8w086vdPArPc8+dKVwj8+Osf3c+\/\/zkrfvjlt+7jx49X3N2pBA4jYKGNCsz9Bh75+yeBafRhPtq0vnt43s2O758fjct6CRDYmYDv3+UbKoG53MwZBAjMFXAeAQIEFhKQwCwE6TIECBAgQIDA\/QQkMPezdqf1BcyAAAECBHYiIIHZyUZaBgECBAgQOJKABOaeu+1eBAgQIECAwCICEphFGF2EAAECBAgQuJXA0HUlMEMq+ggQIECAAIGmBSQwTW+PyV0i4I\/ivkTLsQQITBdwZIsCEpgWd8WcZgn4o7hnsTmJAAECmxSQwGxy20x6SMAfxT2kom8PAtZAgMC3AhKYb030bFTAH8W90Y0zbQIECMwQkMDMQHMKgWMJWC0BAgTaE5DAtLcnZkSAAAECBAicEZDAnAEyvL6AGRAgQIAAgb6ABKYvok2AAAECBAg0LyCBObtFDiBAgAABAgRaE5DAtLYj5kOAAAECBPYgcOM1SGBuDOzyBAgQIECAwPICEpjlTV2RAAECmxHY8a\/g2MwemOg8AQnMPDdnESBAYPMCSV7evn3bPT4+zor8+o7NI1jAZgUkMJvdOhMnQKBpgQ1MLgnMx48fu2t+DccGlmmKOxWQwOx0Yy2LAAECUwX8Go6pUo5rSUAC09JumAuB5QRciQABArsWkMDsenstjgABAgQI7FNAArPPfV1\/VWZAgAABAgRuKCCBuSGuSxMgQIAAAQK3EdhrAnOR1sPDQ1fiohMdTIDA5gXKu59y84uxAAIHEjh8ApOP1qdPn7oSaV+y\/\/m\/Ib5\/\/75Lecl5jiWwlECePc\/gPM287+XdT5n2JVdif4mWY7chsJ1ZHj6BmbpV+VCdivIPj1PjY\/3l\/v\/3\/\/zvbk4c\/fyYLWUwtk+tj409g8VHOV9gbP\/H7MfOa2GsiOQ9mhNrn585rz2HVu5\/6nkq89tjKYE5s6vPnj3rXrx40eVPnBz60yrTn0ukHBo\/15fzcv5\/\/6\/\/uftv\/+XfXxw578jnx2wpg+zFuf1qcTzzzjOQcmh+6c8znGc5x4npAjGLXQxP2eZqp8aHzmmpL\/PO\/PMO5V26NHLe0udvbbFohfUAAAZLSURBVA5rG5T7Zy+Hnq305xnOs5y92lNIYM7sZjb93bt33V9\/\/SUYbPYZyDN85lE3PCDg\/ffd28O3f6\/vvwRm4KPV78pH7KeffuoEg60+A3mG+8+19pDAt32x2+q+m7dvVp6BPMPfPtnb7zl8AlP+xb38y3uJtLe\/rVZAgMAUgbzvee9LpD3lPMcQILC+wOETmGxBPlol0hYE1hJw3\/sLlHc\/5f3v7o4ECMwVkMDMlft8XvmpLeXnpr8mCMSqRP\/w0l\/K\/rj2sEC8hkf03lIg7iVueZ89Xbt4peyvK3119Me1hwViNjyy\/14JzMw9zkOTn9hKpD3zUg2ddtupxKh4pUy7f8f0l+iPaX8rMGT47VF6lhaIe3lOU6a99D32dr0YxapE2v01lrGU\/THtbwWGDL89ar89Epj97u0mV5YXMrHJya8waR\/6FdDd8mYCefcTN7vBzi589Pe\/qQRmZ8+W5cwQyAuZ8BGbgecUAhsXyLuf8P5vfCPvNH0JzJ2g3ea8QD5c549yBAECexTw\/l+1q4c8WQJzyG1vc9F+6mpzX8yKwD0EvP\/3UN7XPSQwM\/czPy3khSuR9sxLHea0GBWvlGmXxZd2ykQ9Vo5REmhFIM9nntMSabcyt1XmMeGmMSpeKdMup5V2ykQ9Vo5REugLSGD6Ihe085KVuOC0Qx9avFLWEKWdMlGPqY8L8Br3udVo3Evc6h57u27xSlmvrbRTJuox9XGBI3tJYMafDaMECLQvYIYECBxQQAJzwE23ZAIECBAgsHUBCczWd\/DC+ed\/Xz53ytAxQ331dTJeRz3Wr9fH9ev9Y6e0c40px93sGBcmsBGBKe\/K0DFDffWSM15HPdav18f16\/1jp7RzjSnHOWZ\/AhKY\/e3pyRVNedFzTPnfVFMvkYuWesq0S6RdzkmZSF8Z75cZL5GxUk+Z9qUx97z+fcbm3D9Wm8DWBKY83zmmvE+pl8haSz1l2iXSLuekTKSvjPfLjJfIWKmnTPvSmHte\/z5jc+4fq92GgASmjX24ZhaTz730Rc\/xp6LcNC99jintUqYvY6WtJEBgXYG8k5fMIMefinKdvOM5prRLmb6MlbaSwC0EJDC3UN3oNfsfnH47yxrqS\/+SkXuUKNdNO\/WUidRL1O1ST5nIMaVMPZF2ibQTaddlqac\/kbYgsGeB\/nPeb2ftQ33pXzJyjxLlummnnjKReom6XeopEzmmlKkn0i6RdiLtuiz19CfSFu0JXJ\/AtLcmM5opkJ+a6lPTHnt5M5Zj6nOWqOeaJXKPcs3Uh\/rLeCnLcWmXesq63b9O2hkvZY5PvUTaGRcE9iqQZ71eW9pjz33Gckx9zhL1XLNE7lGumfpQfxkvZTku7VJPWbf710k746XM8amXSDvjoi0BCUxb+2E2nwXysSjxufn1r3xMvjZGKvVxdX3kFEMECDQiUN79lPWUpr7L9XF1vb5WK3XzuE5AAnOdn7MXFshHKx+dEgtf3uUIEGhYwPvf8OY0ODUJTIOb0uqUysdlaH5jY0PH6yNAYG2By+4\/9o6PjV12F0cTmC4ggZludcgj89+EnFp4xvLhGhpPf8aHxsb6ck7OLTF27Jyx\/vXTLtdJPfdNu9TTTqSdfkHgSAJjz33G8m4MeaQ\/40NjY305J+eWGDt2zlj\/+mmX66Se+6Zd6mkn0k6\/aEtAAtPWftx8NlNfxLy0\/cjkSl\/qiVwvfSnTTj1R2ukbi6Hj0ldHzk87ZYm6PaeecxLleqWs+1IvUcaVywm40v0F8jxPuWve4X7kvNKXeiLXS1\/KtFNPlHb6xmLouPTVkfPTTlmibs+p55xEuV4p677US5RxZVsCEpi29mP12eSFzSRSjkWOKZHj6nrdLv1KAgTaFyjvbsqxqFeS40o79URpKwncUkACc0td125YwNQIECBAYMsCEpgt7565EyBAgACBgwpIYFbaeLclQIAAAQIE5gtIYObbOZMAAQIECBC4r8DXu0lgvlKoECBAgAABAlsRkMBsZafMkwABAgTWFzCDZgQkMM1shYkQIECAAAECUwUkMFOlHEeAAIH1BcyAAIG\/BSQwf0MoCBAgQIAAge0ISGC2s1dmSmB9ATMgQIBAIwISmEY2wjQIECBAgACB6QISmOlWjlxfwAwIECBAgMAXgf8PAAD\/\/+k9mLsAAAAGSURBVAMAKOobO2+sm3cAAAAASUVORK5CYII=","height":337,"width":560}}
%---
%[output:0dc9c2da]
%   data: {"dataType":"text","outputData":{"text":"[07:30:11][INFO]  --- C01 | セクション 5: しきい値と一致率  [Stories L2] ---\n","truncated":false}}
%---
%[output:14642baa]
%   data: {"dataType":"text","outputData":{"text":"    Fingerprint    Threshold    Answered    AgreeRate\n    ___________    _________    ________    _________\n\n      \"ECFP4\"         0.3          24        0.79167 \n      \"ECFP4\"         0.5           5            0.6 \n      \"ECFP4\"         0.7           0            NaN \n      \"ECFP4\"        0.85           0            NaN \n      \"MACCS\"         0.3          55        0.83636 \n      \"MACCS\"         0.5          49        0.81633 \n      \"MACCS\"         0.7          13        0.84615 \n      \"MACCS\"        0.85           7        0.71429 \n\n","truncated":false}}
%---
%[output:7f3195ae]
%   data: {"dataType":"text","outputData":{"text":"[07:30:11][INFO]  --- C01 | セクション 6: DB にない物質  [Stories L2] ---\n","truncated":false}}
%---
%[output:969a2dd8]
%   data: {"dataType":"text","outputData":{"text":"[07:30:11][INFO]  検算 5: 問い合わせ物質は DB にない\n","truncated":false}}
%---
%[output:0a4f3745]
%   data: {"dataType":"text","outputData":{"text":"[07:30:12][INFO]  ECFP4 の上位 3 件:\n","truncated":false}}
%---
%[output:42981a7e]
%   data: {"dataType":"text","outputData":{"text":"[07:30:12][INFO]    1. KETOPROFEN         T=0.42  is_drug=1\n[07:30:12][INFO]    2. ibuprofen          T=0.42  is_drug=0\n[07:30:12][INFO]    3. lactic acid        T=0.25  is_drug=0\n","truncated":false}}
%---
%[output:3bdd5c02]
%   data: {"dataType":"text","outputData":{"text":"[07:30:12][INFO]  MACCS の上位 3 件:\n","truncated":false}}
%---
%[output:25497686]
%   data: {"dataType":"text","outputData":{"text":"[07:30:12][INFO]    1. METHOXSALEN        T=0.65  is_drug=1\n[07:30:12][INFO]    2. vanillin           T=0.64  is_drug=0\n[07:30:12][INFO]    3. KETOPROFEN         T=0.61  is_drug=1\n","truncated":false}}
%---
%[output:4dae4db1]
%   data: {"dataType":"text","outputData":{"text":"[07:30:12][INFO]  --- C01 | セクション 7: まとめ  [Stories L2] ---\n","truncated":false}}
%---
%[output:19175268]
%   data: {"dataType":"text","outputData":{"text":"[07:30:12][INFO]  1. 構造の類似は同定ではなく、候補の絞り込み。確定には保持時間・精密質量・MS\/MS が要る。\n","truncated":false}}
%---
%[output:26628eba]
%   data: {"dataType":"text","outputData":{"text":"[07:30:12][INFO]  2. 問い合わせ物質が DB にあると T=1.0 は当たり前。1 件ずつ外す検算で初めて性能が見える。\n","truncated":false}}
%---
%[output:3aa9f632]
%   data: {"dataType":"text","outputData":{"text":"[07:30:12][INFO]  3. 「高類似」のしきい値は指紋の種類で変わる。ECFP4 と MACCS で同じ値を使わない。\n","truncated":false}}
%---
%[output:96a17a21]
%   data: {"dataType":"text","outputData":{"text":"[07:30:12][INFO]  4. 同じ構造の重複と、ラベルの矛盾（薬か否か）は、正規 SMILES で検算すれば見つかる。\n","truncated":false}}
%---
