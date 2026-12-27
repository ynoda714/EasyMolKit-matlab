%[text] # F03: Turn a molecule into a string of 0s and 1s -- fingerprints
%[text] **The question in chemistry:** We want to find molecules with similar structures among a million compounds. Matching structures pair by pair takes too long. Can structural features be put into a form that a computer compares in an instant?
%[text] **Computer representation:** a fingerprint: the structural features written as a fixed-length string of 0s and 1s (a bit string). "The feature is present = 1, absent = 0". Two bit strings are compared with bit operations alone. The price is that the original structure cannot be recovered, and "collisions" occur, in which different features set the same bit.
%[text] **The idea of the check:** Instead of memorizing bit counts, confirm properties that must hold. The same molecule gives the same fingerprint however it is written. Widening the radius does not reduce the features. Folding collisions can be counted. Bit 0 of MACCS is not used.
%[text] **Prerequisite:** F01 completed; no extra toolbox (MATLAB only)
%[text] **Raw RDKit calls used:** docs/cookbook.md sections 3 (Morgan), 4 (MACCS) and 5 (similarity)
%%
%[text] ## Section 0: Setup
%[text] Find the EasyMolKit root folder and move there, so the lesson runs from any folder.
emkStarts = string({pwd, fileparts(which("logInfo"))});
if matlab.desktop.editor.isEditorAvailable, emkStarts(end+1) = fileparts(matlab.desktop.editor.getActiveFilename); end
for d = emkStarts
    while ~isfolder(fullfile(d, "src", "+emk")) && d ~= fileparts(d), d = fileparts(d); end
    if isfolder(fullfile(d, "src", "+emk")), cd(d); break; end
end
addpath(genpath("src"));
logSection("F03", "Section 0: Setup", "Foundation L1"); %[output:344a8539]
emk.setup.initPython(); %[output:7e13b658]
logInfo("F03: setup complete"); %[output:5d95d499]
%%
%[text] ## Section 1: Morgan fingerprint -- turn the surroundings of each atom into bits
logSection("F03", "Section 1: Morgan fingerprint", "Foundation L1"); %[output:9923882d]
%[text] **Meaning in chemistry:** for each atom, the "surrounding environment" reached by following a few bonds is taken as a feature.
%[text] **Computer representation:** a number is assigned to each environment (a hash value: an integer calculated mechanically from a string or structure, always the same for the same input), mapped to a position in the bit string, and set to 1. The defaults are radius 2 and length 2048. A Morgan fingerprint of radius 2 corresponds to diameter 4 and is therefore called ECFP4. In raw RDKit, radius and fpSize are passed as int32 with pyargs (cookbook section 3). `emk.fingerprint.morgan` is a function that wraps this type trap.
%[text] **Check:** (1) different writings of one molecule give the same fingerprint. (2) The Tanimoto similarity with itself is 1. (3) Different molecules give different fingerprints. Tanimoto similarity is "bits set in both / bits set in either" and runs from 0 (nothing in common) to 1 (identical). F04 covers its use in detail.
names = ["ethanol", "aspirin", "caffeine"];
smiles = ["CCO", "CC(=O)Oc1ccccc1C(=O)O", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"];
nMol = numel(names);
mols = cell(1, nMol);
fps = cell(1, nMol);
for i = 1:nMol
    mols{i} = emk.mol.fromSmiles(smiles(i));
    fps{i} = emk.fingerprint.morgan(mols{i});
end
fpAlt = emk.fingerprint.morgan(emk.mol.fromSmiles("OCC"));   % another writing of ethanol
sameFp = isequal(emk.fingerprint.toArray(fpAlt), emk.fingerprint.toArray(fps{1}));
if ~sameFp
    error("f03:altSmiles", "Different writings of one molecule give different fingerprints");
end
selfSim = double(py.rdkit.DataStructs.TanimotoSimilarity(fps{2}, fps{2}));
if selfSim ~= 1
    error("f03:selfSim", "The similarity of a molecule with itself is not 1");
end
diffFp = ~isequal(emk.fingerprint.toArray(fps{2}), emk.fingerprint.toArray(fps{3}));
if ~diffFp
    error("f03:diffMol", "Different molecules give the same fingerprint");
end
logInfo("Check 1: the two writings (OCC and CCO) give one fingerprint, self-similarity is %.1f, aspirin and caffeine differ", selfSim); %[output:8d496733]
%%
%[text] ## Section 2: Radius and number of ON bits -- count the collisions
logSection("F03", "Section 2: Radius and collisions", "Foundation L1"); %[output:35f0fec9]
%[text] Widening the radius turns more distant environments into features, so the number of distinct features does not fall.
%[text] But the bit string has a fixed length, so different features can land on the same position (a collision).
%[text] The number of collisions is the difference between the number of features before folding (the sparse fingerprint) and the number of ON bits after folding.
%[text] **Check:** the count before folding does not fall as the radius grows. The number of ON bits does not exceed the count before folding. The emk fingerprint has the same number of ON bits as the raw RDKit fingerprint.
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
    error("f03:radiusMonotone", "The number of distinct features fell when the radius was widened");
end
if any(nFolded > nUnfolded, "all")
    error("f03:foldedBound", "The number of ON bits exceeds the count before folding");
end
if ~isequal(nFolded, nRaw)
    error("f03:wrapperMatch", "The emk fingerprint and the raw RDKit fingerprint have different numbers of ON bits");
end
col = find(radii == 2);
tblR2 = table(names', nUnfolded(:, col), nFolded(:, col), nUnfolded(:, col) - nFolded(:, col), ...
    VariableNames=["Name", "Unfolded", "OnBits", "Collisions"]);
disp(tblR2); %[output:7f2be6c7]
logInfo("Check 2: for radius 0 to 3 the count before folding does not fall, and the number of ON bits does not exceed it"); %[output:01cd0e54]
logInfo("ON bits of aspirin (radius 0 to 3): %s", mat2str(nFolded(2, :))); %[output:85564592]
logInfo("Count before folding for aspirin (radius 0 to 3): %s", mat2str(nUnfolded(2, :))); %[output:4655bd90]
%[text] A shorter length gives more collisions (aspirin, radius 2).
sizes = [2048 512 128 32];
collisions = zeros(1, numel(sizes));
for k = 1:numel(sizes)
    onK = sum(emk.fingerprint.toArray(emk.fingerprint.morgan(mols{2}, Radius=2, NBits=sizes(k))));
    collisions(k) = nUnfolded(2, col) - onK;
end
if any(diff(collisions) < 0)
    error("f03:collisionTrend", "Collisions decreased although the length was shortened");
end
logInfo("Check 3: collisions for lengths %s are %s (more when shorter)", mat2str(sizes), mat2str(collisions)); %[output:7783c366]
%[text] **How to read:** a fingerprint is a guide to whether molecules are similar; it cannot prove that they are identical.
%%
%[text] ## Section 3: MACCS keys -- 166 features chosen by people
logSection("F03", "Section 3: MACCS keys", "Foundation L1"); %[output:7acdd6d7]
%[text] **Meaning in chemistry:** whether a molecule has structural keys chosen by people, such as functional groups and ring sizes.
%[text] **Computer representation:** a bit string of length 167. Bit 0 is not used, so there are effectively 166 keys (sources write either 166 or 167). No emk function is used; raw RDKit is called (cookbook section 4).
%[text] **Check:** the length is 167, bit 0 is OFF for every molecule, and there are at most 166 ON bits.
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
    error("f03:maccsCheck", "The MACCS length or bit 0 is not as expected");
end
if ~isequal(cellfun(@sum, maccsArr), maccsOn)
    error("f03:maccsSum", "The number of ON bits from toArray differs from the RDKit value");
end
logInfo("Check 4: MACCS has length %d, bit 0 is OFF for all molecules, ON bits: %s", maccsLen(1), mat2str(maccsOn)); %[output:97b08d40]
%%
%[text] ## Section 4: Convert to a MATLAB array
logSection("F03", "Section 4: toArray", "Foundation L1"); %[output:62af2f87]
%[text] `emk.fingerprint.toArray` turns a fingerprint into a logical row vector. Use it for machine-learning features and your own calculations.
%[text] **Check:** the type is logical, the shape is 1 x length, and the ON positions match GetOnBits of RDKit. RDKit numbers bits from 0; MATLAB indices start at 1.
arrAsp = emk.fingerprint.toArray(fps{2});
if ~islogical(arrAsp) || ~isequal(size(arrAsp), [1 2048])
    error("f03:arrayShape", "The type or shape of toArray is not as expected");
end
onBits = cellfun(@double, cell(py.list(fps{2}.GetOnBits())));
if ~isequal(find(arrAsp) - 1, onBits)
    error("f03:onBitsMatch", "The ON bit positions do not match RDKit");
end
logInfo("Check 5: toArray is a logical 1 x %d, and the positions of the %d ON bits match RDKit", numel(arrAsp), numel(onBits)); %[output:4bd6372b]
%%
%[text] ## Section 5: Look at the bit patterns
logSection("F03", "Section 5: Bit patterns", "Foundation L1"); %[output:7565db0d]
figure("Name", "F03 Morgan bits"); %[output:8f9f7948]
for i = 1:nMol %[output:group:8e56938f]
    bits = emk.fingerprint.toArray(fps{i});
    subplot(nMol, 1, i); %[output:8f9f7948]
    stem(find(bits), ones(1, sum(bits)), "Marker", "none", "LineWidth", 1);
    xlim([1, 2048]);
    ylim([0, 1.5]);
    ylabel(names(i));
    set(gca, "YTick", []);
    if i == 1
        title("Morgan (ECFP4, 2048 bits)");
    end
    if i == nMol
        xlabel("Bit position");
    end
end %[output:group:8e56938f]
figure("Name", "F03 MACCS bits"); %[output:3c9309fd]
imagesc(cell2mat(maccsArr(:))); %[output:3c9309fd]
colormap([1 1 1; 0 0.45 0.74]); %[output:3c9309fd]
yticks(1:nMol); %[output:3c9309fd]
yticklabels(names); %[output:3c9309fd]
xlabel("MACCS key position (1 to 167)"); %[output:3c9309fd]
title("MACCS keys"); %[output:3c9309fd]
density = [nFolded(:, col)' / 2048; maccsOn / 166];
logInfo("Fraction ON: Morgan %s, MACCS %s", mat2str(round(density(1, :), 3)), mat2str(round(density(2, :), 3))); %[output:639b5764]
%[text] **Which to use:** for similarity search and machine learning, use Morgan, which makes fine distinctions. When a person wants to read which functional groups are present, use MACCS, whose keys have fixed meanings.
%%
%[text] ## Section 6: Summary
logSection("F03", "Section 6: Summary", "Foundation L1"); %[output:3c34cb64]
logInfo("1. A fingerprint writes structural features as a fixed-length string of 0s and 1s. One molecule gives one fingerprint however it is written."); %[output:3615dd6d]
logInfo("2. Folding causes collisions, so there can be fewer ON bits than original features. Collisions can be counted."); %[output:678594b6]
logInfo("3. A fingerprint is a guide to similarity, not a proof of identity. The shorter it is, the more collisions."); %[output:77342f09]
logInfo("4. MACCS has length 167 and bit 0 is not used. Sources give different counts, so check for yourself."); %[output:84692738]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:344a8539]
%   data: {"dataType":"text","outputData":{"text":"[08:55:05][INFO]  --- F03 | Section 0: Setup  [Foundation L1] ---\n","truncated":false}}
%---
%[output:7e13b658]
%   data: {"dataType":"text","outputData":{"text":"[08:55:05][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:5d95d499]
%   data: {"dataType":"text","outputData":{"text":"[08:55:05][INFO]  F03: setup complete\n","truncated":false}}
%---
%[output:9923882d]
%   data: {"dataType":"text","outputData":{"text":"[08:55:05][INFO]  --- F03 | Section 1: Morgan fingerprint  [Foundation L1] ---\n","truncated":false}}
%---
%[output:8d496733]
%   data: {"dataType":"text","outputData":{"text":"[08:55:06][INFO]  Check 1: the two writings (OCC and CCO) give one fingerprint, self-similarity is 1.0, aspirin and caffeine differ\n","truncated":false}}
%---
%[output:35f0fec9]
%   data: {"dataType":"text","outputData":{"text":"[08:55:06][INFO]  --- F03 | Section 2: Radius and collisions  [Foundation L1] ---\n","truncated":false}}
%---
%[output:7f2be6c7]
%   data: {"dataType":"text","outputData":{"text":"       Name       Unfolded    OnBits    Collisions\n    __________    ________    ______    __________\n\n    \"ethanol\"         6          6          0     \n    \"aspirin\"        25         24          1     \n    \"caffeine\"       25         25          0     \n\n","truncated":false}}
%---
%[output:01cd0e54]
%   data: {"dataType":"text","outputData":{"text":"[08:55:09][INFO]  Check 2: for radius 0 to 3 the count before folding does not fall, and the number of ON bits does not exceed it\n","truncated":false}}
%---
%[output:85564592]
%   data: {"dataType":"text","outputData":{"text":"[08:55:09][INFO]  ON bits of aspirin (radius 0 to 3): [6 16 24 31]\n","truncated":false}}
%---
%[output:4655bd90]
%   data: {"dataType":"text","outputData":{"text":"[08:55:09][INFO]  Count before folding for aspirin (radius 0 to 3): [7 17 25 32]\n","truncated":false}}
%---
%[output:7783c366]
%   data: {"dataType":"text","outputData":{"text":"[08:55:09][INFO]  Check 3: collisions for lengths [2048 512 128 32] are [1 1 2 6] (more when shorter)\n","truncated":false}}
%---
%[output:7acdd6d7]
%   data: {"dataType":"text","outputData":{"text":"[08:55:09][INFO]  --- F03 | Section 3: MACCS keys  [Foundation L1] ---\n","truncated":false}}
%---
%[output:97b08d40]
%   data: {"dataType":"text","outputData":{"text":"[08:55:09][INFO]  Check 4: MACCS has length 167, bit 0 is OFF for all molecules, ON bits: [9 21 46]\n","truncated":false}}
%---
%[output:62af2f87]
%   data: {"dataType":"text","outputData":{"text":"[08:55:09][INFO]  --- F03 | Section 4: toArray  [Foundation L1] ---\n","truncated":false}}
%---
%[output:4bd6372b]
%   data: {"dataType":"text","outputData":{"text":"[08:55:10][INFO]  Check 5: toArray is a logical 1 x 2048, and the positions of the 24 ON bits match RDKit\n","truncated":false}}
%---
%[output:7565db0d]
%   data: {"dataType":"text","outputData":{"text":"[08:55:10][INFO]  --- F03 | Section 5: Bit patterns  [Foundation L1] ---\n","truncated":false}}
%---
%[output:8f9f7948]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4AeybsYst23Wni44cDAoUd9R\/gbPuqENnEo4M72IEmkDBKLggcxEyTDJYgaeD4QbixZ6gn8aZZ1BgJUqEzEUMwiiQA9MG0xeEkMSLHs5m7tfvrvt2161Tp+qcqtp71\/6Mf3fttfauvdb+dnWfpdPSxf\/z\/yQgAQlIQAISkEBlBC46\/08CEpCABCQggZkEXJ6bgA1M7hswvwQkIAEJSEACswnYwMxG5gMSkIAE8hOwAgm0TsAGpvU3wPNLQAISkIAEKiRgA1PhpVmyBPITsAIJSEACeQnYwOTlb3YJSEACEpCABE4gYANzAjQfyU\/ACiQgAQlIoG0CNjBt37+nl4AEJCABCVRJwAbmpGvzIQlIQAISkIAEchKwgclJ39wSkIAEJCCBlggseFYbmAVhupUEJCABCUhAAtsQsIHZhrNZJCABCUggPwEr2BEBG5gdXaZHkYAEJCABCbRCwAamlZv2nBKQQH4CViABCSxGwAZmMZRuJAEJSEACEpDAVgRsYLYibR4J5CdgBRKQgAR2Q8AGZjdX6UEkIAEJSEAC7RCwgWnnrvOf1AokIAEJSEACCxGwgVkIpNtIQAISkIAEJLAdgZYamO2omkkCEpCABCQggVUJ2MCsitfNJSABCUhAArUTKLN+G5gy78WqGiZwdXU1ePpD8cHFKwQjP7avSDc1zjqewfZFvC\/W9GN9nzXoUHxojrX9OD5ibkhDc2ksHQ89T2zKGtYpCUjgMAEbmMNsnJFANgL9D7i+v3Vh5H94ePiQlnEqJmJNGifGHErjjIkhxqnSZ5jv+8T6Yk3swTjmGUccix9z2CGfdag\/x\/pDYv2huaE46+fsP7RHSzHPKoEhAjYwQ1SMSaBwAnz4haJUfMapZRxiDh3yiTNfkqiJD\/s1ajpnb55FUVeM+5Z5YiF8JQEJLEPABmYZju4igUUJ8KHNhx6bYvEZo\/CJIXziiDExxqkiFvP4jGMNPkpjMTdkWZdqaA0x9sSiQ+vTOON4Jh3z\/JjimbE16dyhvdmHOcT4y2c+\/pc5xLp0lhh+WOYZh5hTEpDAMgRsYJbh6C4SKIIAH5RpIfgoYoz5UEURO8WyT6pDe6R5Dq1P44zTvXgeEQvL+JBY099jbC3rmU8tz6OIMX+qYp8l9jq1Bp+TwF4J2MDs9WY9V\/UE4sMPe+ph+OBE8Txj9kMRK9VSY4gaGWMPKc52aD6Ns1eIOGPsGmJvRH1r7O+eEmiVgA1MqzfvuaslEB+GfCAi\/EOHYQ6xjjUxDp\/YFMVzsZbnUxGPNWmcGHNLiv0P7cccinny44fwY27IMj9l7dia2IP9Yx2WODHU94kpCUhgHgEbmHm8GlztkbcmkH7QjY2ZQ1FfOiaGzwclYkwMMQ6Fj0XEsUNiLvZinCrWpzHGaTzGqU3XpPH+eMo61oTS5yOGTeMx7sfxUcz3LXOhmMOPMTZ8bIg4CoaMlQQkcDoBG5jT2fmkBIon0P\/wPLdg9jt3j3OfL6GGc85Qe\/3nnN1nJbAkgeIbmCUP614SkIAEJCABCeyDgA3MPu7RU0hAAhKQgARSArsf28Ds\/oo9oAQkIAEJSGB\/BGxgJtzp4+Njp2TgO+A74Dsw4x3w92YxnxsTPuaqXGIDc+Ta+IX16tWr7vb2VsnAd8B3wHfAd6C6d+CTTz55aqaOfNxVN20Dc+TKaGDevHnT3d3ddff398Xq5cuXTyexzmXuqBaevJO11LpxnWf9rNZSay11+p4u83sJjqGpd886PsOePiB29o8NzMQLvb6+7m5ubooV9XEUrHWef09wrIEnd11LrbXUKdPzf35g2Fct97+3OuM8\/D7bm2xg9najnqcMAlYhAQlIQAKrErCBWRXvdptfXl52fFWI3S7r\/EzUZ53zuY09IdMxOqfNyfQ0bmNPyXSMzvy5WnjOP9n0J2xgprMqemW8zO+LLNZY5\/JXI1OZLk9g+R19T5dlWgvPZU\/9fDcbmOc89CQgAQlIQAISqIDAOg1MBQe3RAlIQAISkIAE6iVgA1Pv3Vm5BCQgAQnsjIDHmU7ABmY6K1dKQAISkIAEJFAIARuYQi7CMiQgAQnkJ2AFEqiHgA1MPXdlpRKQgAQkIAEJvCdgA\/MehEYCEshPwAokIAEJTCVgAzOVlOskIAEJSEACEiiGQJMNzNXVVXdIxdyMhWQgYEoJSEACEqiFQJMNzMPDQ3dItVycdUpAAhKQgARaJtBkA5NeePpNTBrPMTanBCQgAQlIQALTCDTdwNC8pN\/E4E\/D5ioJSEACEpCABHISSBqYnGWYWwISkIAEJCABCUwnYAMznZUrJSABCUhAAh8TMJKFQNMNDH8+4s9GIfwst2BSCUhAAhKQgARmEWi6gYEUTUsIfw1940e\/6r772W\/W2Hp0T3KSe3TRgcnPfvnb7uvf+9mBWcMlEjjnvks8DzXt8Uyca2E9bcfPOryeHP+RQAMEmm9gGrhjjygBCUhAAhLYHYHmG5j481HY3d2wB5LA2gTcXwISkEAGAk03MDQt8eejsBnuwJQSkIAEJCABCcwk0HQDM5OVy8skYFUSkIAEJNAggeYbGL6FSdXgO+CRJSABCUhAAtURaLqBiT8bpXb2DfqABCQgAQlIQAKbE2i6gYF2+u0LY2JKAhKQgAQkIIF1CZy7e9MNDA0L374AMSxjJQEJSEACEpBA2QSabmDKvhqrk4AEJCCB9Qi4c+0Emm5g+NYlvoUJW\/uFWr8EJCABCUigBQJNNzBcME1MahkrCUhAAmsTcH8JSOA8As03MOfh82kJSEACEpCABHIQaL6B4U9HqXJcgjklsD0BM0pAAhKom0DTDQyNC39CSlX3dVq9BCQgAQlIoA0CTTcwbVxxmae0KglIQAISkMA5BJpsYPjmBQEOm4qYkoAEJCABCUigbAJNNjAPDw9d+mejdFz2dVmdBCQgAQlIQAIQaLKB4eCIb16wob4fca0EJCABCUhAAl3XFQShyQaGRgVxD9gQ38QQUxKQgAQkIAEJlE2gyQaGRgVxNdgQvpKABCQggWIJWJgEPhBosoGJ09O4xFgrAQlIQAISkEA9BJpuYOq5JiuVgASKIGAREpBAMQSab2Div\/\/CjTDGKglIQAISkIAEyibQdANDw+Kfkcp+Qa3uGQEdCUhAAhJ4T6DpBuY9A40EJCABCUhAApURaLqB4dsXvoXhzrD4jNUBAoYlIAEJSEAChRBouoHhDmhaQvhKAhKQgAQkIIHyCdTUwJRP0wolIAEJSEACEtiEgA3MJphNIgEJSEACEshFYJ95bWD2ea+eSgISkIAEJLBrAjYwu75eDycBCUggPwErkMAaBGxg1qDqnhKQgAQkIAEJrErABmZVvG4uAQnkJ2AFEpDAHgnYwOzxVj2TBCQgAQlIYOcEbGB2fsEeLz8BK5CABCQggeUJ2MAsz9QdJSABCUhAAhJYmYANzMqAt9r+8fGxe\/36dYd9nrMsj\/qsc9k7+Yrp22U3Xni3r+p8XHjn5berpdZa6uSGaqnVOrmtOmQDU8c9Ha0yfuiOLsy8wDqXvwCZynR5Asvv6Hu6LNNaeC576ue7rd7APE+nJwEJSEACEpCABM4nYAMzkSHd7qm6+OIP7\/608\/adHldTHCOtkbxv356W8+KL33co3W+J8VCdS+y79B611Mm5o1bu69T7Zp+1FXXOyXPx7mcnx5lOqXXOuZZam9YJq8fHdX\/PPL77U\/WpSms9dY8tniuoztHPi6l1xro9WhuYI7d6eXnZXV9fdy9evOhub29P0q8\/\/U6HTn1+ynPUx1Gwsf4nP\/xW9\/mPX55U8w++\/c3uaz\/9\/knPRv4hS339OofW5Y7VUiecotZ\/\/ru\/Pvm+2WdtRZ3YqbnOeYen5hhaR421vaf8jkFD5ykhViPTErgdqmEqT9bxGcZnGe\/0nnSxp8OscRYu\/e7urru\/v1cy8B3wHWjnHfCud3PXfIat8fmYe08bmAk3QBNzc3PTKRn4DvgO+A74DtT2DvAZNuGjrrolNjDVXZkFS6AJAh5SAhKQwCgBG5hRPE5KQAISkIAEJFAiARuYEm\/lSE1XV1cdSpfhhyIePjZiuWxaA+NQ1BM+NmJbWvKGnvK++yd87Dv36f8Zh54CG\/8zlDti2CiHcShiW1hy9vMQC8Vc+NixWMwtbdO8sTcxFD4WP4SPwsfir62xPOkc41DUFD42YmvZoRzEQpE3fOxYLOaWtmne2JsYCh+LH8JH4WPx1xZ5UJoHPxTx8LFjsZjbi7WBqewmeUEfHh46xJjysfghfBQ+Fp+1OZTmZkw9IXwUPhZ\/yzrJR94QufsxfBRrsPis3UrkIy9iTF4sfggfhY\/FZ+3aGspDjBpC+Ch8LD5iHMJfq96hvYn1c6cx5vAR4xD+WnWy79j+6RzjqAmLjxiH8NlzDQ3tTSxyY8nbj+Ej5kP4rF1DQ3sT6+dOY8zhI8Yh\/DVqjD3Zv58rjTGHjxiH8FH4WPzYd0\/WBqbM29xNVfzg8ANU+oGoE5VeZ8n11XDP8KulzrFaeVdLOsehWqgTcZYSdKjOEmqzhvkEbGDmM8v6RE0\/gPziqqVe6kTUnPWCR5JHfdTIeGSpUzMJ1MSzpvuHK6LmmVey2fKojxoZb5b4SKKSajlSarbp4QYmWzkmnkqgtB+2Q3VTJ2I+LGM1nwD8+KWGGM\/fwSeOEYArfI+tyz1PnYg6wjJW8wnAjztHjOfvsO4T1ERt62apc3cbmArvrZYXmh+6EJgZY5UESiTgz1WJt1JfTUtWXMs7ueSZ5+xlAzOHVkFrebERJdEYMA7ho\/Cx+KzNLeqgnhA+Ch+Lv2Wd5CMvYkxuLH4IH4WPxWftViIfeRFj8mLxQ\/gofCw+a3OI3NQQwkfhY\/ER4xB+jnojP7mpIXwsPmIcwmdtblFH1ITFR4xD+FvWSb5+7jTGHD5iHMK3zq8IBBcisAkfi48Yh\/BR+Fh8nt+bbGAqvFFexlCUHz52LBZzW9tjdTEf2ro28g3ljhiWNYhxCH9rDeWOGDbqYRyK2BaWnP08xEIxFz52LBZzS9s0b+xNLDQ3FuvXsNR0aN90jvHDw5f\/C8VYPxSLuaUtufp7EkNpHD8U8fCxEVvLDuUghtKc+KGIh4+N2JqWPKHIEz52bizW78XawOzlJj2HBCQgAQlIoCECNjANXbZHlcDaBNxfAhKQwFYEbGC2Im0eCUhAAhKQgAQWI2ADsxhKN8pPwAokIAEJSKAVAjYwrdy055SABCQgAQnsiIANzIKX6VYSkIAEJCABCWxDwAZmG85mkYAEJCABCUhgmMBJURuYk7D5kAQkIAEJSEACOQnYwOSkb24JSEACEshPwAqqJGADU+W1WbQEJCABCUigbQI2MG3fv6eXgATyE7ACCUjgBAI2MCdA8xEJSEACEpCABPISsIHJy9\/sEshPwAokIAEJVEjABqbCS7NkCUhAAhKQQOsEbGBafwPyn98KJCABCUhAArMJ2MDM1qGDyAAAEABJREFURuYDEpCABCQgAQnkJmADk\/sGzC8BCUhAAhKQwGwCNjCzkfmABCQgAQlIQAK5CdjA5L4B80tAAhKQgAQkMJuADcxsZD4gAQlIQAL5CVhB6wRsYFp\/Azy\/BCQgAQlIoEICNjAVXpolS0AC+QlYgQQkkJeADUxe\/maXgAQkIAEJSOAEAjYwJ0DzEQnkJ2AFEpCABNomYAPT9v17eglIQAISkECVBGxgJlzb4+Njp54zkIc8fAd8B3wH6ngHJnzMVbnEBubItfED+urVq+729lbJwHfAd8B3wHegunfgk08+efoP4Uc+7qqbrrSB2Y4zDcybN2+6u7u77v7+vli9fPnyCYp1LnNHtfDknayl1lrqlOkyP0NwTFXL\/e+tTs7DZ9jTB8TO\/rGBmXih19fX3c3NTbGiPo6Ctc7z7wmONfDkrmuptZY6ZXr+zw8M+6rl\/vdWZ5yH32dP2tE\/NjA7ukyPIgEJSEACEmiFgA3MTm768vKy46tCbMlHoj7rXPaGZLosT3aTKRSW1XumHXbZnZfdjfr8HbUs07V2s4FZi+zG+8YP3cZpZ6ezztnIjj4g06OIZi+Q6WxkRx+Q6VFEsxbUwnPWoWYutoGZCczlEpBAxQQsXQIS2A0BG5jdXKUHkYAEJCABCbRDwAamnbv2pPkJWIEEJCABCSxEwAZmIZBuIwEJSEACEpDAdgRsYLZjnT+TFUhAAhKQgAR2QsAGZicX6TEkIAEJSEACLRHYsoFpiatnlYAEJCABCUhgRQI2MCvCdWsJSEACEpDA+QTcYYiADcwQFWMSkIAEJCABCRRNwAam6OuxOAlIQAL5CViBBEokYANT4q1YkwQkIAEJSEACowRsYEbxOCkBCeQnYAUSkIAEPibQfANzdXXVpfoYkREJSEACEpCABEoj0HQDQ+Py8PDQpSrtgqwnPwErkIAEJCCB8gg03cCUdx1WJAEJSEACEpDAFALNNzB8C5NqCrRt1+wj28\/\/9fPu69\/7Wffvf\/yP2Qfiuc9++dvZz235wJ\/+zT91f\/uP\/zaakjNwltFFZ0x+97PfdN\/40a\/O2GH4UWqm9uHZ86LszbvBLlh83hHOEjp0JtauVRd3yZ1SV0mCDeeGVb8uOMGsHw+f83Cu8GFHLPyt7aFzLFHHECfYwCjdHwbUkcbOHcO4n6e\/J\/dHXurszw35rKXWmJuSI9bu2TbdwKR\/Oorxni\/bs0lAAhKQgAT2QuBoA7OXg6bn4BsXfGxfxJUEJCABCUhAAmUTaLKB4dsWrgXbF3ElAQlIQAISOJOAj69MoMkGJpjy7UuMtRKQgAQkIAEJ1EOg6QaGb19sYup5Wa1UAhKYQcClEtg5gaYbmGhesKGd37fHk4AEJCABCeyCQNMNDN\/A9LWLW\/UQEshPwAokIAEJrEqgyQaGb1ugiu2LuJKABCQgAQlIoGwCTTYwfOvCtWD7Iq52QMAjSEACEpDArgk02cCkN5p+A5PGHUtAAhKQgAQkUC6BphsYmpf0Gxj8ha7KbSQgAQlIQAISWJFA0w3MilzdWgISkIAEJCCB2QSmP9B8A8O3LiGwpWN8JQEJSEACEpBAeQSabmDSPx\/1x+VdlRVJQAISkMDaBNy\/HgJNNzB82xJXlY4jppWABCQgAQlIoEwCTTcwcSU0L3wDg42YVgISkMD2BMwoAQlMJWADM5WU6yQgAQlIQAISKIZA0w1MfOuCLeZGLEQCGQmYWgISkEAtBJpuYLiktHlJx8wpCUhAAhKQgATKJNB8A8N\/7yVVmdfUSlWeUwISkIAEJDCNQNMNDI1LfOsSdho2V0lAAhKQgAQkkJNA0w1MH7y+BCQgAQlIQAJ1EGi6geFbl\/gWJmwd12aVEpCABCQggWIIZCmk6QYG4jQxqWWsJCABCUhAAhIom0DzDUzZ12N1EpCABCRwlIALmiRgA9PktXtoCUhAAhKQQN0EbGDqvj+rl4AE8hOwAglIIAMBG5gM0E0pAQlIQAISkMB5BGxgzuPn0xLIT8AKJCABCTRIwAamwUv3yBKQgAQkIIHaCdjA1H6D+eu3AglIQAISkMDmBGxgNkduQglIQAISkIAEziVQfwNzLgGfl4AEJCABCUigOgI2MNVdmQVLQAISkIAEzidQ+w42MLXfoPVLQAISkIAEGiRgA9PgpXtkCUhAAvkJWIEEziNgA3Mev2Kefnx87F6\/ft1hiylqoBDqs84BMGeEvmL69oxd1n\/0qzof1092ZoaLL\/7Q\/e4Xf+\/P05kc08druf9a6nz7to7f+ek7sPTYBmZpopn2ix+6TOknp40fuskPZFpYC0\/w1FJraXXC7pAuvvh99yf\/8g+HpouJ18S0llrrqfPt039oLeZlzFCIDUwG6KaUgAQkIAEJSOA8AjYwE\/nRlZesOEapNfKfaNEpdfLc1ueaW+eXNb59+pPDoVpZg76cfxxdO2dN1MrefMM159kpa9l3yrpja6LOdB17R82MEfMX7\/6E8\/j4tsPG\/OO7P5Omunj3LUnqLzkeqnXJ\/U\/dizOjYJLWefGe2aG9L554ffWOfukv9x4eyhvxtFZi5I9z4C8p9kbp\/hfv+KQ++S7eMUGMQ\/06Iz7VXgzk6T97MZC3vyb1Wf\/c\/0OUefT3yIeFOxzYwBy51MvLy+76+rp78eJFd3t7W6yoj6NgS6zzL\/\/8z7qv\/fT73fe\/+58pcxZPnvv0r\/5iU\/ZwpFDsFJ6f\/\/hl95Mffmu0xh98+5tPDKbsN2cNNVLrP\/\/dX3fUMefZKWuX4h91YiMve8MFP94RLCx\/\/el3npgeOhPPrvVe\/Oi\/\/heQznpPOcMW4tzBDJYUioUXOlQDHOEa8+zBXuGvbakxaiUXuamB8Rrq78\/ZYZDmIj\/r0li\/znRuyph3sp+n\/xzvOHmx\/bkhn7XsG3OM\/9PP\/zs4j76jnIfPMD7Lnh7Y0T8XOzrLKkfh0u\/u7rr7+\/tdyfN4n74DvgO+A228A3yGrfIBmXlTG5gJF0ATc3Nz0ykZ+A74DvgO+A7U9g7wGTbho666JZkamOo4WbAEJCABCUhAAgURsIEp6DIsRQISkIAEJDBKwMkPBGxgPqCoZ3B1ddWhtGL8UMTDx0Ysl01rYByKesLHRmxLS95Q5A0fOxaLuS0staA0F34o4uFjI7aFHcpHLBQ1hI8di8Xc0jbNG3sTQ+Fj8UP4KHws\/toay5POMQ5FTeFjI7aWHcpBLBR5w8eOxWJuaZvmjb2JofCx+CF8FD4Wf22RB6V58EMRDx87Fou5vVgbmMpukhf04eGhQ4wpH4sfwkfhY\/FZm0NpbsbUE8JH4WPxt6yTfOQNkbsfw0exBovP2q1EPvIixuTF4ofwUfhYfNauraE8xKghhI\/Cx+IjxiH8teod2ptYP3caYw4fMQ7hr1Un+47tn84xjpqw+IhxCJ89z9Tg40N7E4vcWB7sx\/AR8yF81q6hob2J9XOnMebwEeMQ\/ho1xp7s38+VxpjDR4xD+Ch8LH7suydrA7On2yzwLPzg8ANUYGnPSqJO9CyoM4tADffMgWqpc6xW3tWSznGoFupEnKUEHaqzhNqsYT4BG5j5zLI+UdMPIL+4aqmXOhE1Z73gkeRRHzUyHlm636mVTlYTz5ruH66Imle6urO3jfqokfHZGy60QUm1LHSkxbexgVkc6TYblvbDdujU1ImYD8tYzScAP36pIcbzd\/CJYwTgCt9j63LPUyeijrCM1XwC8OPOEeP5O6z7BDVR27pZ6tzdBqbCe6vlheaHLgRmxtiKZek7JuDP1Y4vt9Kj1fJO5sJrA5OL\/Jl5ebER29AYMA7ho\/Cx+KzNLeqgnhA+Ch+Lv2Wd5CMvYkxuLH4IH4WPxWftViIfeRFj8mLxQ\/gofCw+a3OI3NQQwkfhY\/ER4xB+jnojP7mpIXwsPmIcwmdtblFH1ITFR4xD+FvWSb5+7jTGHD5iHMK3zq8IBBcisAkfi48Yh\/BR+Fh8nt+bbGBqutH3tfIyht6Hnv5XSVNisX5rS22Rk3FoLBZzW9h+PeSMGBYfMQ7hb62h3BHDRj2MQxHbwpKzn4dYKObCx47FYm5pm+aNvYmF5sZi\/RqWmg7tm84xDsX68LERW8sO5SCG0pz4oYiHj43YWnYoBzGU5sQPRTx8bMTWtOQJRZ7wsXNjsX4v1gZmLzfpOSQgAQlIQAINEZjTwDSExaNKQAISkIAEJFAyARuYkm\/H2iQgAQlIYAcEPMIaBGxg1qDqnhKQgAQkIAEJrErABmZVvG4uAQlIID8BK5DAHgnYwOzxVj2TBCQgAQlIYOcEbGB2fsEeTwL5CViBBCQggeUJ2MAsz9QdJSABCUhAAhJYmYANzMqA3T4\/ASuQgAQkIIH9EbCB2d+deiIJSEACEpDA7gnYwKx+xSaQgAQkIAEJSGBpAjYwSxN1PwlIQAISkIAEzidwZAcbmCOAnJaABCQgAQlIoDwCNjDl3YkVSUACEpBAfgJWUDgBG5jCL8jyJCABCUhAAhL4mIANzMdMjEhAAhLIT8AKJCCBUQI2MKN4nJSABCQgAQlIoEQCNjAl3oo1SSA\/ASuQgAQkUDQBG5iir8fiJCABCUhAAhIYImADM0TFWH4CViABCUhAAhIYIWADMwLHKQlIQAISkIAEyiRgAzN8L0YlIAEJSEACEiiYgA1MwZdjaRKQgAQkIIG6CGxXrQ3MdqzNJAEJSEACEpDAQgRsYBYC6TYSkIAEJJCfgBW0Q8AGZsJdPz4+dkoGvgO+A74DvgM1vgMTPuaqXGIDc+TaeFlfvXrV3d7eKhn4DvgOHHkH\/D3h78ry3oFPPvnk6T+EH\/m4q27aBubIldHAvHnzpru7u+vu7++L1cuXL59OYp3L3FEtPHkna6m1ljpluszPEBxT1XL\/e6uT8\/AZ9vQBsbN\/bGAmXuj19XV3c3NTrKiPo2Ct8\/x7gmMNPLnrtFb8UlVLnfCrpdZa6pTp+b+TYJhq6t3HOn6f7U02MHu7Uc8jAQlIQAISaICADcxOLvny8rLjq0JsviMdz0x91nmc05wVMp1Da9pamU7jNGeVTOfQOr62Fp7HT3L6ChuY09kV9WS8zEUVNVCMdQ5AOTMk0zMBDjwu0wEoZ4ZkeibA3uO18OyVvai7qwZmUTJuJgEJSEACEpBAsQRsYIq9GguTgAQkIAEJbEKgyiQ2MFVem0VLQAISkIAE2iZgA9P2\/Xt6CUhAAvkJWIEETiBgA3MCNB+RgAQkIAEJSCAvARuYvPzNLgEJ5CdgBRKQQIUEbGAqvDRLloAEJCABCbROwAam9TfA8+cnYAUSkIAEJDCbQPMNzNXVVYcgF5axkoAEJCABCUigXAJNNzA0LA8PD+XezjaVmUUCEpCABCRQHYGmG5jqbsuCJSABCUhAAhJ4IpC\/gXkqI88\/fPvCtzBkx+IzVhKQgAQkIAEJlE2g6QaGq6FpCeErCUhAAhKQQA0EWq+x+Qam9RfA80tAAhKQgARqJNB8A8Ofjs30SlAAAAviSURBVFLVeInWLAEJSGB7AmaUQF4CTTcwNC7x56Owc67ju5\/9pkNznql17b\/\/8T+6r3\/vZ93P\/\/XzWUf423\/8t+4bP\/rVs2f+9G\/+qSP+LHjEYT3PjS0jD+vG1qRzp54p3SPG1DYndzw3x8KeO6DuOc8tvZb81MGZl9ibnyHubmivsbmh9WMx6v3sl78dW\/Jsbm5umEzZn\/fk0HnTAobyB3vehXQt40PnoyZqizXkZzxHPD+Uc84eS68dY7F0rjn7wXfK\/c7Z07XDBJpuYIaRGJWABGogYI0SkEDbBJpvYPgWJlXbr4Onl4AEJCABCdRBoOkGJv5slNo6rs0q8xOwAglIQAISyEmgyQaGb1yAju2LuJKABCQgAQlIoGwCTTYwfOPCtWD7Il6DrFECEpCABCTQMoEmG5iWL9yzS0ACEpCABPZA4MQGZg9H\/\/IM8SckPMZYJQEJSEACEpBA2QSabmBoWPgTUtlXZHUSkIAEJLAbAh5kMQJNNzCLUXQjCUhAAhKQgAQ2JdBkA8M3L0E5xli\/jQkqWglIYKcEPJYEdkOgyQYmvT2allAadywBCUhAAhKQQLkEmmxgaFj4xoVrwaYipiQggZUIuK0EJCCBhQg02cDQsNDEwBCbipiSgAQkIAEJSKBsAk02MGVfidWtSMCtJSABCUhgJwSabGD4xoVvYbhDbCpiSgISkIAEJCCBsgk02cBwJTQxYRmHiK0mN5aABCQgAQlIYBECzTYw0KNpwSoJSEACEpCABMolMFRZ0w0MQNI\/HzEmpiQgAQlIQAISKJtA0w0MDUt8CxO27OuyOglIQAIS2J6AGUsk0HQDU+KFWJMEJCABCUhAAscJNN3A8K1LfAsT9jgyV0hAAhLYloDZJCCBjwk03cCAgyYmtYyVBCQgAQlIQAJlE2i+geGbF64oLGMlAQmkBBxLQAISKI9A0w0MTUv6DQx+eVdkRRKQgAQkIAEJ9Ak03cD0YeiXScCqJCABCUhAAn0CNjB9IvoSkIAEJCABCRRPoOkGhj8f8WejEP7HN2ZEAhKQgAQkIIHSCDTdwHAZNC0hfCUBCUhAAhKQwAIEVt6i+QZmZb5uLwEJSEACEpDACgRsYFaA6pYSkIAEJJCdgAXsnIANzM4v2ONJQAISkIAE9kjABmaPt+qZJCCB\/ASsQAISWJWADcyqeN1cAhKQgAQkIIE1CNjArEHVPSWQn4AVSEACEtg1ARuYXV+vh5OABCQgAQnsk4ANzD7vNf+prEACEpCABCSwIgEbmBXhbrn14+Nj9\/r16w67Zd65uajvd7\/4++7iiz\/MfXTT9dRZA0+g1FJrLXUG0\/\/7k\/\/pewqMhVTL\/VvnQhe+wTZ7bWA2QFdWivihK6uqj6uhzj\/5l3\/4eKKwCHXSwBRW1mA5tdRaS51Aptbf\/eJ\/MSxa1Ol7uuwV1cK0ljqXvZ3nu9nAPOehJwEJSEACEmiYQD1Ht4GZeFd0u33xZ5DHx7dPf7Z5fPcnnJyKY6xVw8UXv3\/3dfrvu7dvH2ed9+Ldn4rSZ06tk32One3LNdPv42LkTHPrZK\/Hld8FcqDH3rs2t9b+83N9akBznztU50XvHUn3HZtL100ZX7y77ynrWBO1pu8u8TFN3f9i5Lzp\/kPrLt6dAUVdUSfPEcf2RRwR\/9JO\/xnhGcRzkRP\/FKW1nvJ8\/xlqQufW1d\/33DovJt5vP+9cf2qdsW6P1gbmyK1eXl5219fX3YsXL7rb29tn+skPv9X9+tPvPIv112zlUx9Hwa6V82s\/\/X73g29\/c9Z5P\/2rv+g+\/\/HLD89QH3X+n\/\/xvQ+xKfWyD\/nH1nIX3MnYmv4cew6dKerE9p8Z8jnj3NxD+4zF\/vLP\/6yjXmy6jhphik3ja46pA83JQX1DdcINfkN7jc0NrR+LkYP3aGxNzEWtf\/zf\/23yewqPKfuzhloi1yF76OzkiXc26sSyJ3v392MtzxBnDfsyniOeZ585z\/TXUuPQ\/ffXzfGXqKuf79w6uQM49\/dd2p9aJ+v4DOOzDP57kg3Mkdvk0u\/u7rr7+3slA98B3wHfAd+B6t4BPsOOfNRVOW0DM+HaaGJubm46JQPfgb2\/A57Pd3x\/7wCfYRM+6qpbYgNT3ZVZsAQkIAEJSEACNjC+AxIoiIClSEACEpDANAI2MNM4FbXq6uqqQ2lR+KGIh4+NWC6b1sA4FPWEj43Ylpa8ocgbPnYsFnNbWGpBaS78UMTDx0ZsCzuUj1goaggfOxaLuaVtmjf2JobCx+KH8FH4WPy1NZYnnWMciprCx0ZsLTuUg1go8oaPHYvF3NI2zRt7E0PhY\/FD+Ch8LP7aIg9K8+CHIh4+diwWc3uxNjCV3SQv6MPDQ4cYUz4WP4SPwsfis3Zc68ymuRlTTwgfhY\/FX6eS4V3JR94Qq\/oxfBRrsPis3UrkIy9iTF4sfggfhY\/FZ+3aGspDjBpC+Ch8LD5iHMJfq96hvYn1c6cx5vAR4xD+WnWy79j+6RzjqAmLjxiH8NlzDQ3tTSxyY8nbj+Ej5kP4rF1DQ3sT6+dOY8zhI8Yh\/DVqjD3Zv58rjTGHjxiH8FH4WPzYd0\/WBmZPt1ngWfjB4QeowNKelUSd6FlQZxaBGu6ZA9VS51itvKslneNQLdSJOEsJOlRnCbVZw3wCRTUw88tv74mafgD5xVVLvdSJqLnUtyrqo0bGpdZZY1018azp\/uGKqLnU9yLqo0bGpdRZUi2lMOnXYQPTJ1KJX9oP2yFs1ImYD8tYzScAP36pIcbzd\/CJYwTgCt9j63LPUyeijrCM1XwC8OPOEeP5O6z7BDVR25EsTU7bwFR47bW80PzQhcDMGKskUCIBf65KvJW2a6rlncx1SzYwucifmZcXG7ENjQHjED4KH4vP2tyiDuoJ4aPwsfhb1kk+8iLG5Mbih\/BR+Fh81m4l8pEXMSYvFj+Ej8LH4rM2h8hNDSF8FD4WHzEO4eeoN\/KTmxrCx+IjxiF81uYWdURNWHzEOIS\/Wp0DG5OvnzuNMYePGIfwB7ZbLUS+fu40xhw+YhzCX62oZOPIR4ic4WPxEeMQPgofi8\/ze5MNTIU3yssYivLDx47FYm5re6wu5kNb10a+odwRw7IGMQ7hb62h3BHDRj2MQxHbwpKzn4dYKObCx47FYm5pm+aNvYmF5sZi\/RqWmg7tm84xDsX68LERW8sO5SCG0pz4oYiHj43YWnYoBzGU5sQPRTx8bMTWtOQJRZ7wsXNjsX4v1gZmLzfpOSTQLgFPLgEJNEjABqbBS\/fIEphKgK+f+4pniQ+NI7aEPZQjjS+Rxz0kIIH6CNjA1HdnVlwagZ3Xw1fVqaJ5ILb20Q\/lOBRfux73l4AEyiFgA1POXViJBKoiEI1M36aHYC50Spxnee6QjTnmET5iHMJXEpDA\/gjYwNR\/p55AAqsSiEYgbP\/bj\/DD9oshjnieOSx+CH8oTizEWsZhGSOeJRbCJ46GYsSVBCSwDwI2MPu4R08hgdUIRCMQNm0SlkzK\/uyNltzXvSQggX0SOL+B2ScXTyUBCWQgQBODbGIywDelBCojYANT2YVZrgS2JkAzkYoGo18DMdb04\/jEEWvwsfghfOLhYyNGPESMufCxESOO8IkrCdRAwBrPI2ADcx4\/n5bArgnQEPQVByYeY2zfJ4aII8Yh\/NCxWMxjeSa1MSaO8NGhMXNKAhLYBwEbmH3co6eQgAQkMJOAyyVQNwEbmLrvz+olUDSB9JuQogu1OAlIoDoCNjDVXZkFS2AfBDyFBCQggXMI2MCcQ89nJSABCUhAAhLIQsAGJgt2k+YnYAUSkIAEJFAzARuYmm\/P2iUgAQlIQAKNErCByXTxppWABCQgAQlI4HQCNjCns\/NJCUhAAhKQgAS2JfAhmw3MBxQOJCABCUhAAhKohYANTC03ZZ0SkIAEJJCfgBUUQ8AGppirsBAJSEACEpCABKYSsIGZSsp1EpCABPITsAIJSOA9ARuY9yA0EpCABCQgAQnUQ8AGpp67slIJ5CdgBRKQgAQKIWADU8hFWIYEJCABCUhAAtMJ2MBMZ+XK\/ASsQAISkIAEJPBE4P8DAAD\/\/xzxD68AAAAGSURBVAMAp9wO3h2lVNsAAAAASUVORK5CYII=","height":337,"width":560}}
%---
%[output:3c9309fd]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aezbsc4cy3Un8LFxI8HBLqQNFqBggIl24w1IwBATx7vJjcRsn4CBJUDvwHXAl2CmZDdS4GjhQE+wGxEwQECBLdiBISgQIPP\/mYe32Lfnm5lvpqequ3+G6lb1qeruU78aso+v7D\/\/k\/8hQIAAAQIECKxM4M8P\/ocAAQIECBC4UMDy3gIKmN4n4P0ECBAgQIDAxQIKmIvJ3ECAAIH+AjIgsHcBBczefwH2T4AAAQIEViiggFnhoUmZQH8BGRAgQKCvgAKmr7+3EyBAgAABAk8QUMA8Ac0t\/QVkQIAAAQL7FlDA7Pv87Z4AAQIECKxSQAHzpGNzEwECBAgQINBTQAHTU9+7CRAgQIDAngRuuFcFzA0xPYrAWgSeP3\/+aKpz83Oxekjm2lbxtm\/nM27nMk5s2hKfa1k3FxcjQGA\/AgqY\/Zy1nRL4SuBYETAXT+zDhw+H9F895NNFYplrW2Kfpr78J9ftfMaJ1YKME5u2xGuNnsANBDxiQwIKmA0dpq0QuLdACowUHdP3Jpa5xNPnOuO2JZa5NmZMgACBcwUUMOdKWUdgYwJzBUQKisRvsdVznlNr0ufdae27E2+vj43b+zJuW92TWI3Tt9cZV8vcYs2DCRC4mYAC5maUHkRgmwL5sFchkT7XS+w0z07L89POfUfW5r6sr3GuqyWWuWMt87U2fa6PrRUnQGAcAQXMOGchEwJLC9z1+ecUAnNrUkSkzc1NN5A1WdvGE2tbzWVd4rlOn+uM0+c647Rcp9cIEBhbQAEz9vnIjsCiAvlY18c7fa7bFyaW6\/TV6jr9rVqePX1WcpmL17rMza1JbNrqnmN91ud5acfWiBMgMJaAAmas89h2Nna3SoF83KetNpL43Ec\/scxlXfpcZ9y2xDLXxi4Zn3tv3lPPzT25Tl+xXGecWFpdJ6YRIDCugAJm3LORGYG7CNRHO\/1TXpj78tFvW2Lts3LdzmecWK3JOLFpS7zWHOuzJvdlvsa5rpZY5o61zNfa9Lk+tlacAIFxBPZUwIyjLhMCnQWmH+lj19N4pT2N57ptta7t2\/mM27mME5u2xOda1rXx9jrjtrXrjhUox9a39xoTIDCWgAJmrPOQDQECCwkcK14Wep3HEtiQwJhbUcCMeS6yIkDgxgL5tyw3fqTHESDQUUAB0xHfqwkQIEDgtIAVBOYEFDBzKpPYx48fDxoDvwG\/Ab8Bv4E1\/gYmn7TNXCpgThxlfqy\/+MUvDq9evdIY+A3s8jfgz76\/\/9b9G\/jZz3728L+En\/jcrW5aAXPiyFLA\/OY3vzm8ffv28P79+9W2N2\/ePOx07fuoM7CfsX+Lp87ntz\/9+aFanenI\/an93Cr3Mkl\/7jOzttq599xrP+fmc+26f\/4v\/\/3h77d\/\/G\/\/c5i\/o+fO5LFY5sqhPZ\/E02ruWJ811do1eVa+YQ9AG\/uHAubMA33x4sXh5cuXq23JP1tNv+Z9VO7Zx172U3teU3\/qfP7wo58cqq1hX6f2c6s9lEn6c5+ZtdXOvede+zk3n2vX\/eE\/\/SR\/HTz8pq591q3unzuTx2KZq3e355N4Ws0d67OmWrumnvUAtLF\/KGA2dqC2Q4AAAQIE9iCggNnDKX\/a47Nnzw75V4npP11e8J8xl2Yf9jPm2SQr5xOFcdvWzuePP\/jRIf810h9\/8MNx0S\/IbGvnc8HWL1qqgLmIa72L6w\/Eenfwdeb287XHaFfOZ7QT+TqfrZ1PCpd\/+a\/\/4+tNrvhqa+ez1FEMX8AstXHPJUCAAAECBNYroIBZ79nJnAABAgQIHBPYfFwBs\/kjtkECBAgQILA9AQXM9s7UjggQINBfQAYEFhZQwCwM7PEECBAgQIDA7QUUMLc39UQCBPoLyIAAgY0LKGA2fsC2R4AAAQIEtiiggNniqdpTfwEZECBAgMCiAgqYRXk9nAABAgQIEFhCQAGzhGr\/Z8qAAAECBAhsWkABs+njtTkCBAgQILBNgWUKmG1a2RUBAgQIECAwiIACZpCDkAYBAgQIECBwvoAC5nwrKwkQIECAAIFBBBQwgxyENAgQINBfQAYE1iOggFnPWcmUAAECBAgQ+CyggPkMoSNAoL+ADAgQIHCugALmXCnrCBAgQIAAgWEEFDDDHIVE+gvIgAABAgTWIqCAWctJyZMAAQIECBD4IqCA+ULRfyADAgQIECBA4DwBBcx5TlYRIECAAAECAwk0BcxAWUmFAAECBAgQIPCIgALmERxTBAgQIEDgpIAFXQQUMF3YvZQAAQIECBC4RkABc42eewkQINBfQAYEdimggNnlsds0AQIECBBYt4ACZt3nJ3sC\/QVkQIAAgQ4CCpgO6F5JgAABAgQIXCeggLnOz939BWRAgAABAjsUUMDs8NBtmQABAgQIrF1AAXPtCbqfAAECBAgQuLuAAubu5F5IgAABAgQIXCuggLlW0P0ECBAgQIDA3QVWUcA8f\/58cZh7vGPxTXgBAQIECJwpYNnaBYYtYBQUa\/9pyZ8AAQIECCwnMGwBs9yWPZkAAQL9BWRAgMB1At0LmPyblmq1lVxnXH3GablOy7harqu1sYyn8TaWuVxrBAgQIECAwPoEuhYwKSI+fPhwqJbrEOa67TPOXOJpGSeWlutqbTzjabyNZS7XecY57ePHj4dq56y3hsDYArIjQGCrAvWtSr\/VPWZfXQuYJJAiolquj7UUHHNzdW\/6dv7Y+nbNJePXr18fXr169dDevXt3ya3WEiBAgACBuwn86le\/evhW5ZuVb9fdXnznF3UvYFJotO2S\/adoeeq9l7wna9++fXt4\/\/79Q\/v2228T0q4QcCsBAgQILCOQb1R9r968ebPMSwZ4avcCpjVIQdJejzR+8eLF4eXLlw\/t2bNnI6UmFwIECBAg8EUg36j6XuXb9WViY4OuBUz+7UmKlmq5Lt+ME6\/rub7WZF3a3Jo29t3654esz3U7b0yAAAECBAisQ6BrAROiFBHVct22xHNdfcZp7XXGbZvOT6+nazOflnh6jQABAgQIEDgiMFC4ewEzkIVUCBAgQIAAgZUIKGBWclDSJECAAIEDAgJfBBQwXygMCBAgQIAAgbUIKGDWclLyJECgv4AMCBAYRkABM8xRSIQAAQIECBA4V0ABc66UdQT6C8iAAAECBD4LKGA+Q+gIECBAgACB9QgoYNZzVv0zlQEBAgQIEBhEQAEzyEFIgwABAgQIEDhfYE0FzPm7spIAAQIECBDYtIACZtPHa3MECBAgQGCbAgqYbZ6rXREgQIAAgU0LKGA2fbw2R4AAgf4CMiCwhIACZglVzyRAgAABAgQWFVDALMrr4QQI9BeQAQECWxRQwGzxVO2JAAECBAhsXEABs\/EDtr3+AjIgQIAAgdsLKGBub+qJBAgQIECAwMICCpiFgfs\/XgYECBAgQGB7AgqY7Z2pHREgQIAAgc0LLF7AbF7QBgkQIECAAIG7Cyhg7k7uhQQIECBA4KSABScEFDAngEwTIECAAAEC4wkoYMY7ExkRIECgv4AMCAwuoIAZ\/ICkR4AAAQIECHxfQAHzfRMRAgT6C8iAAAECjwooYB7lMUmAAAECBAiMKKCAGfFU5NRfQAYECBAgMLSAAmbo45EcAQIECBAgMCeggJlT6R+TAQECBAgQIPCIgALmERxTBAgQIECAwJgC8wXMmLnKigABAgQIECDwIKCAeWDwDwIECBAgcL2AJ9xPQAFzP2tvIkCAAAECBG4koIC5EaTHECBAoL+ADAjsR0ABs5+ztlMCBAgQILAZAQXMZo7SRgj0F5ABAQIE7iWggLmXtPcQIECAAAECNxNQwNyM0oP6C8iAAAECBPYioIDZy0nbJwECBAgQ2JCAAuaGh+lRBAgQIECAwH0EFDD3cfYWAgQIECBAYF7gSVEFzJPY3ESAwDUCf\/rbvz5Uu+Y5f\/Y3f3eods1zRrm3TNKfyqn2nbXVTt3zlPl6z9y9NTft59ZeE2uff+o5tfbYuppv+1o7F6u5aV9r23jF0teZZFytYu09c+Nan\/7UfNaktetyndbGtjhWwGzxVO2JAAECBM4XsHKVAgqYVR6bpAkQIECAwL4FFDD7Pn+7J0Cgv4AMCBB4goAC5globiFAgAABAgT6Cihg+vp7O4H+AjIgQIDACgUUMCs8NCkTIECAAIG9Cyhg9v4L6L9\/GRAgQIAAgYsFFDAXk7mBAAECBAgQ6C2ggOl9At5PgAABAgQIXCyggLmYzA0ECBAgQIBAbwEFTO8T8H4CBAgQIEDgYgEFzMVkbiBAgACB\/gIy2LuAAmbvvwD7J0CAAAECKxRQwKzw0KRMgEB\/ARkQINBXQAHT19\/bCRAgQIAAgScIKGCegOYWAv0FZECAAIF9Cyhg9n3+dk+AAAECBFYpoIBZ5bH1T1oGBAgQIECgp4ACpqe+dxMgQIAAAQJPElhpAfOkvbqJAAECBAgQ2IiAAmYjB2kbBAgQIEDgpMCGFihgNnSYtkKAAAECBPYioIDZy0nbJwECBPoLyIDAzQQUMDej9CACBAgQIEDgXgIKmHtJew8BAv0FZECAwGYEFDCbOUobIUCAAAEC+xFQwOznrO20v4AMCBAgQOBGAgqYG0F6DAECBAgQIHA\/AQXM\/az7v0kGBAgQIEBgIwIKmI0cpG0QIECAAIE9CdyzgNmTq70SIECAAAECCwooYBbE9WgCBAgQIHC9gCfMCShg5lTECBAgQIAAgaEFFDBDH4\/kCBAg0F9ABgRGFFDAjHgqciJAgAABAgQeFVDAPMpjkgCB\/gIyIECAwPcFFDDfNxEhQIAAAQIEBhdQwAx+QNLrLyADAgQIEBhPYJMFzPPnz49KPzZ39CYTBAgQIECAwFACmyxgPnz4cBT5sbmjN3Wd8HICBAgQIEBgKrDJAma6SdcECBAgQIDAtgROFjD33G7+651q7Xsrlr7iGbet4ukTn+vnYlmbljmNAAECBAgQWIfAUAVM\/uudalVUpK9Y+lwXba6rtfGaT5941mQ8bTWX+Yyn864JECBAgMATBdy2sMBQBUyKiGq172lxkeuaO6d\/bP1jc9Nnf\/z48VBtOueaAAECBAiMIvDN7393SMs3a5SclshjmAImhUsKimrtZhPLfFobv+f49evXh1evXj20d+\/e3fPV3kWAAIHLBdyxW4G\/+Ie\/P\/z41798+F7l27VViGEKmGPAVbSkiEmr62Prl4q\/ffv28P79+4f27bffLvUazyVAgAABAlcJ\/Otf\/tXhtz\/9+cP36s2bN1c9a+SbhylgqjhJgZJWaNN4rmsu66q18Zq\/Zf\/ixYvDy5cvH9qzZ89u+WjPIrBFAXsiQKCTwB9\/8MPDH370k4fvVb5dndJY\/LXDFDDZaYqQtiWWNhc7Fa\/59G3Ls3JdfcZp0+vENAIECBAgQGBMgaEKmDGJZLVKAUkTIECAwKYFVlvA+Dcmm\/5d2hwBAgQIEHhUYLUFzKO76j8pAwIECBAgQGBBAQXMgrgeTYAAAQIECFwii73gEQAAEABJREFUcP5aBcz5VlYSIECAAAECgwgoYAY5CGkQIECAQH8BGaxHQAGznrOSKQECBAgQIPBZQAHzGUJHgACB\/gIyIEDgXAEFzLlS1hEgQIAAAQLDCChghjkKiRDoLyADAgQIrEVAAbOWk5InAQIECBAg8EVAAfOFwqC\/gAwIECBAgMB5AgqY85ysIkCAAAECBAYSUMA0h2FIgAABAgQIrENAAbOOc5IlAQIECBAYVaBLXgqYLuxeSoAAAQIECFwjoIC5Rs+9BAgQINBfQAa7FFDA7PLYbZoAAQIECKxbQAGz7vOTPQEC\/QVkQIBABwEFTAd0ryRAgAABAgSuE1DAXOfnbgL9BWRAgACBHQooYHZ46LZMgAABAgTWLqCAWfsJ9s9fBgQIECBA4O4CCpi7k3shAQIECBAgcK3A+guYawXcT4AAAQIECKxOQAGzuiOTMAECBAgQuF5g7U9QwKz9BOVPgAABAgR2KKCA2eGh2zIBAgT6C8iAwHUCCpjr\/NxNgAABAgQIdBBQwHRA90oCBPoLyIAAgXULKGDWfX6yJ0CAAAECuxRQwOzy2G26v4AMCBAgQOAaAQXMNXruJUCAAAECBLoIKGC6sPd\/qQwIECBAgMCaBRQwaz49uRMgQIAAgZ0KdCpgdqpt2wQIECBAgMBNBBQwN2H0EAIECBAgcAcBr\/gioID5QmFAgAABAgQIrEVAAbOWk5InAQIE+gvIgMAwAgqYYY5CIgQIECBAgMC5AgqYc6WsI0Cgv4AMCBAg8FlAAfMZQkeAAAECBAisR0ABs56z2m2mf\/Y3f3eYtk4Yw7629Vkyybn3nIrNzbc51vypWDt\/7rie3fbtvW38sXF7T43b9RU71rdra3xsbcXPXVfrj\/X1nPRzaxJ\/rP3pb\/\/6kNbeW+sTr9bOLzmud6ev91QObZ\/5uVb3zPXt\/e38uc85dn\/7rIzb57X3VDxrpq3m0k\/n9nqtgNnryds3AQIECBBYsYACZk2HJ1cCBAgQIEDgQUAB88DgHwQIECBAgMCaBC4pYNa0L7kSIECAAAECGxZQwGz4cG2NAAECBEYQkMMSAgqYJVQ9kwABAgQIEFhUQAGzKK+HEyBAoL+ADAhsUUABs8VTtScCBAgQILBxAQXMxg\/Y9gj0F5ABAQIEbi+ggLm9qScSIECAAAECCwsoYBYG9vj+AjIgQIAAge0JKGC2d6Z2RIAAAQIENi+ggFn8iL2AAAECBAgQuLWAAubWop5HgAABAgQIXC9w4gkKmBNApgkQIECAAIHxBBQw452JjAgQIECgv4AMBhdQwAx+QNIjQIAAAQIEvi+ggPm+iQgBAgT6C8iAAIFHBRQwj\/KYJECAAAECBEYUUMCMeCpyItBfQAYECBAYWkABM\/TxSI4AAQIECBCYE1DAzKmI9ReQAQECBAgQeERAAfMIjikCBAgQIEBgTAEFzPy5iBIgQIAAAQIDCyhgBj4cqREgQIAAgXUJ3C9bBcz9rL2JAAECBAgQuJGAAuZGkB5DgAABAv0FZLAfAQXMfs7aTgkQIECAwGYEFDCbOUobIUCgv4AMCBC4l4AC5l7S3kOAAAECBAjcTEABczNKDyLQX0AGBAgQ2IuAAmYvJ22fBAgQIEBgQwIKmA0dZv+tyIAAAQIECNxHQAFzH2dvIUCAAAECBG4osKkC5oYuHkWAAAECBAgMLKCAGfhwpEaAAAECBO4gsMpXKGBWeWySJkCAAAEC+xZQwOz7\/O2eAAEC\/QVkQOAJAgqYJ6C5hQABAgQIEOgrsIoC5vnz518pTa+\/mvx8cc6az0t1BAjsW8DuCRBYocDwBUwKkQ8fPnyhnV5\/mZgM2nsmUy4JECBAgACBlQsMX8Cs3Ff6BE4LWEGAAAECFwvcvYDJv0Gp1mZbsfQVr\/GxPusyVy3X1RLLuO1rnHharqvlWiNAgAABAgTWIXDXAibFQv6rnWq5LqaKpa94xpk\/1mdd5qrlOuunLfHpmjaWuVxP79vJtW0SIECAAIHVCdy1gJnqpHCoWAqIahU7p6970h9b376nXZN7qrXxufHHjx8P1ebmxQgQIECAwAgC3\/z+d4e0fLNGyGepHLoWMA+b+vSPFBEpMqp9Cp39n7qn+rNv\/LSw7qn+U+jof16\/fn149erVQ3v37t3RdSYIECBAgEBPgb\/4h78\/\/PjXv3z4XuXb1TOXJd\/dtYBJ4XLLzV3zvFP3vn379vD+\/fuH9u23394ybc8iQIAAAQIXCxy74V\/\/8q8Ov\/3pzx++V2\/evDm2bPXxuxYw+TcdKRSq5TqC6SuWPrFz2vS+XJ9zX9Zkbd5VLdeJH2svXrw4vHz58qE9e\/bs2DJxAgQIECDQVeCPP\/jh4Q8\/+snD9yrfrq7JLPjyuxYw2UcKhWq5rlax6tt4jdNnPn21XFerWPrE2j7jtIrXONdpudYIECBA4FwB6wj0Fbh7AdN3u95OgAABAgQIbEFAAbOFU7QHAjsUsGUCBPYtoIDZ9\/nbPQECBAgQWKWAAmaVxybp\/gIyIECAAIGeAgqYnvreTYAAAQIECDxJQAHzJLb+N8mAAAECBAjsWUABs+fTt3cCBAgQILBSgScWMCvdrbQJECBAgACBTQgoYDZxjDZBgAABAqsQkOTNBBQwN6P0IAIECBAgQOBeAgqYe0l7DwECBPoLyIDAZgQUMJs5ShshQIAAAQL7EVDA7Oes7ZRAfwEZECBA4EYCCpgbQXoMAQIECBAgcD8BBcz9rL2pv4AMCBAgQGAjAgqYjRykbRAgQIAAgT0JKGDuedreRYAAAQIECNxEQAFzE0YPIUCAAAECBJYSmHuuAmZORYwAAQIECBAYWkABM\/TxSI4AAQIE+gvIYEQBBcyIpyInAgQIECBA4FEBBcyjPCYJECDQX0AGBAh8X0AB830TEQIECBAgQGBwAQXM4AckPQL9BWRAgACB8QQUMOOdiYwIECBAgACBEwIKmBNApvsLyIAAAQIECEwFFDBTEdcECBAgQIDA8AIKmJNHZAEBAgQIECAwmoACZrQTkQ8BAgQIENiCwMJ7UMAsDOzxBAgQIECAwO0FFDC3N\/VEAgQIEOgvIIONCyhgNn7AtkeAAAECBLYooIDZ4qnaEwEC\/QVkQIDAogIKmEV5PZwAAQIECBBYQkABs4SqZxLoLyADAgQIbFpAAbPp47U5AgQIECCwTQEFzDbPtf+uZECAAAECBBYUUMAsiDvSoz9+\/Hh49+7dIf1IeT01l+zDfp6qt\/x93\/z+d4f\/8P\/+9yH98m9b\/g1+b8sbX\/OGrZ1P\/txs6c\/PNWf72L1bLWAe2\/Mu5+oP+FY2bz9jn+Q3v\/+nw3\/8\/\/9n7CQvyM7v7QKsDku3dj5b+\/Oz1E9CAbOUrOcSIECAAIHVCawnYQXMmWeVCn\/Nrba5xj188+m\/jpi2Ne9n7gyu3U\/rM\/f8W8Xm3jMXq\/188+nfxHzTnN9cHjXfzs3F2vka17r0FWv7xKft1Px0fa5rP8fubeNz4zxj2ubWtbFa38ba8an5Wlvr0les3U\/ij7W6p+1r\/Vwsc238FuM8c67Vs9v9VGxu\/bFY3XOsP3Zf4sfuqXjWVHsslrlaV\/v5ZvLn55vmz9I54zyznrXFXgFz4lSfPXt2ePHixeH169eHV69erbYl\/2w1\/dr28eNf\/\/IwbdnHWvcz53\/tflqfueffKjb3nrnYf\/6\/\/yvHc0g\/N9\/mU\/OnYu18jeve9BVr+8Sn7dT8dH2u584n8WrtM+fGta7t59a1sVrbxtrxqflaW+vSV6zdT+KPtbqn7Wv9XCxzbfzS8dz6PHOu1dp2PxWbW38sVvcc64\/dl\/ixeyqeNdUei2Wu1uXPTf4Apa\/YU\/o8Mzb5huVblmduqSlgTpxmDv3t27eH9+\/fawz8BvwG\/Ab8Blb3G8g37MSnbpXTCpgzji1FzMuXLw8aA7+Brf8G7M9vfHu\/gXzDzvjUrW6JAmZ1RyZhAgQIECBAQAHjN0BgIAGpECBAgMB5AgqY85ysIkCAAAECBAYSUMAMdBhLpPL8+fND2vTZiaV9HV\/H1VzeiaWtYwffZZmc076L\/PsosbR\/v1rPP5Nz2jTjxNKm8VGv53JNLG2ac2Jp0\/hI13P5JZY2zTOxtGl8pOtj+c3FE0sbKf9pLnP5JZY2t3YuPl23h2sFzIZPOT\/yDx8+HNIyrq1mnFhaxhVfQz+Xb2LZS1rGa9hHckyuyTkt48TSMk4sLePE1tCSa3JOy7hyzjixtIwrPmo\/l2NiyT8t48o948TSMq74SP1cXokl57SMK9+ME0vLuOIj9cfymosnlr2kZTzSPiqXubwSS85pGbdrE0tr4zW\/t36oAmZv+PZLoATyF1KN9X0FtnYW9tP393Tq7afO59T8qedveV4Bs+HT9cMf\/3Dzv0WljZ+pDLck4O+G8U8zfy+knZnpLpcpYHZ57OvcdP4wb+0v3uwnLXtb56l8l3XtI3vJ+LsZIwLLCmzxN5c\/Q2nZ27J66326Ama9Z3d25vkDkD8IZ99gIYEnCNTvLL+1jJ\/wCLfcWSDnlPO6+rUeQKCDgAKmA\/o9X7m1v6Cyn\/hVn7FGgMDlAvkztKXiJfuJQvUZa9sWUMBs+HzzB3lLf0FlL2k5suoz1nYvAOBCAX83XAhm+ZACCpghj+V2SeUvqmr11Hz8K5ZxxdfaZw9r3M+xvI\/FRz+fY3kfi4++nza\/Y3s4Fm\/vHXVcf2bSV45r3k\/toe3Xup9jeR+Lt3ve01gBs+HTzo+9be1WK97G1jJO7tNcE0ubxu9yfcVLknPa9BGJpU3jo18n57RpnomlTeOjXs\/lmljaNOfE0qbxka6n+eW6bW2uFW9jo42T41xOc\/HE0ubWjxKbyy+xtGmOiaVN43u8VsDs8dTtmQABAgQIrFxAAbPyAzwcDnZAgAABAgR2J6CA2d2R2zABAgQIEFi\/wPUFzPoN7IAAAQKH9v+YdQscW9vPFs7EHm4roIC5raenbVjg1Adhbn4uVkSZa1vF276dz7idyzixaUt8rmXdXHzE2KlcT83fck8jvCs5VKu91fW0r3n9+AIyvE5AAXOdn7t3JpCPxdyW5+KJ5f9bIP30nsQy17bE2nW5buczTqzWZJzYtCVea7bQ32M\/eUccW6\/E0trYsfG56x67\/9gzEk9u1XKd59R12ydeLfFaWzE9gS0JKGC2dJr2sgqBfFTycZkmm1jmEk+f64zblljm2tgWx9nnY\/s6Nf\/YvefO5R1p566\/Zl3ekzZ9Rs56Gp9e1z1za2tuvhclsG4BBcy6z0\/2dxbIxyMfiva1uU68jT11fM5zak36vDutfV\/i7fWxcXtfxm2rexKrcfrpdWJpibctsWptPOOKp891tVxXSyzjtq9xG69x5qollpbr6jNOy\/WtWz03fVo9P+O2Vfwp\/a2e85R3u4fAqAIKmFFPRl6rFsgHpwqJ9LleYkN5dlqen3buO7I292V9jXNdLbHMXdLq3vR1f\/pcty2xPDf9XIhSePQAAAKASURBVDxz1TKfcfq0jNs2fUbWJFZrMk6sWq5r7lZ9np1npU\/LOO\/JuG2JZe7SlvtOPafWXPps6wmsWUABs+bTk\/vmBPIhOrWpuTX1gZubmz4va7K+jSfWtprLusRznT7XGd+i5Vl5Zj0r1zW+Vb\/EM2+V27nP2cIezt2rdQQuEVDAXKJl7YYEnr6VfFDqw5s+1+3TEst1+mp1nf5WLc+ePiu5zMVrXebm1iQ2bXXPkn3emZzSlnyPZxMgsD0BBcz2ztSOBhDIh3naKq3E5z7YiWUu69LnOuO2JZa5NnbJ+Nx78556bu7JdfqK3aLPM\/OcPDetrhO7d+v9\/mP7PSevuGXd9BnH4tN1rgmsVUAB0+nkvHbdAvlgXPOBqPvzjGqJtSq5rrnqE6s1GVe87ROvNcf6rMk9ma9xrqsllrlLWt2bvu5Pn+u2JZbnpp+LZ65t7bo2nnE7V89KLHP3bHlnvT\/vba8rnljmLm25r56RPteXPsN6AlsUUMBs8VTtaRGB6Yfj2PU0XslM47luW61r+3Y+43Yu48SmLfG5lnVtvL3OuG3tunM\/msfub+MZt8\/OdbVpfHqddRWbjnNdbW7NY7F2Lnut6+rz3Bo\/1mddWq3JuG0Vf6zP+rn5xKtN5xOfxrKPufh0nWsCKxT4krIC5guFAQECU4G9fQi38tHfyj6mv0fXBFoBBUyrYUyAwFcC534Iz1331cNdEFijgJyHEVDADHMUEiFAgAABAgTOFVDAnCtlHQECBPoLyIAAgc8CCpjPEDoCBAgQIEBgPQIKmPWclUwJ9BeQAQECBAYRUMAMchDSIECAAAECBM4XUMCcb2VlfwEZECBAgACBB4F\/AwAA\/\/8sXnCbAAAABklEQVQDANXSXw7zfq8HAAAAAElFTkSuQmCC","height":337,"width":560}}
%---
%[output:639b5764]
%   data: {"dataType":"text","outputData":{"text":"[08:55:10][INFO]  Fraction ON: Morgan [0.003 0.012 0.012], MACCS [0.054 0.127 0.277]\n","truncated":false}}
%---
%[output:3c34cb64]
%   data: {"dataType":"text","outputData":{"text":"[08:55:11][INFO]  --- F03 | Section 6: Summary  [Foundation L1] ---\n","truncated":false}}
%---
%[output:3615dd6d]
%   data: {"dataType":"text","outputData":{"text":"[08:55:11][INFO]  1. A fingerprint writes structural features as a fixed-length string of 0s and 1s. One molecule gives one fingerprint however it is written.\n","truncated":false}}
%---
%[output:678594b6]
%   data: {"dataType":"text","outputData":{"text":"[08:55:11][INFO]  2. Folding causes collisions, so there can be fewer ON bits than original features. Collisions can be counted.\n","truncated":false}}
%---
%[output:77342f09]
%   data: {"dataType":"text","outputData":{"text":"[08:55:11][INFO]  3. A fingerprint is a guide to similarity, not a proof of identity. The shorter it is, the more collisions.\n","truncated":false}}
%---
%[output:84692738]
%   data: {"dataType":"text","outputData":{"text":"[08:55:11][INFO]  4. MACCS has length 167 and bit 0 is not used. Sources give different counts, so check for yourself.\n","truncated":false}}
%---
