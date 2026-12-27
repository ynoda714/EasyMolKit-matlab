%[text] # C01: Screening seized material -- narrow down candidates by structural similarity
%[text] **The question in chemistry:** We want to compare an unknown seized substance with a reference database (DB). If we look for "similar" structures, can we tell whether it is likely a drug or an everyday chemical?
%[text] **Computer representation:** structure -\> fingerprint (a vector of 0/1) -\> Tanimoto coefficient (0 to 1)
%[text] **The idea of the check:** If the queried substance is in the DB, T=1.0 is a matter of course and tests nothing. So we take entries out of the DB one at a time, query the rest, and count whether first place is in the right class.
%[text] IMPORTANT: structural similarity is not "identification". Identification for a court needs retention time, accurate mass and MS/MS. This lesson goes only as far as "narrowing down candidates".
%[text] **Prerequisite:** no extra toolbox (MATLAB only)
%[text] **Raw RDKit calls used:** docs/cookbook.md sections 2 (SMILES) and 4 (MACCS)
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
logSection("C01", "Section 0: Setup", "Stories L2"); %[output:1ea95a00]
emk.setup.initPython(); %[output:17c4a5f1]
logInfo("C01: setup complete"); %[output:3c5d94b6]
%%
%[text] ## Section 1: Read the reference DB and check the SMILES
logSection("C01", "Section 1: Read and check the reference DB", "Stories L2"); %[output:876f0d4c]
%[text] **Meaning in chemistry:** one row of the DB = one known substance (name, structure, drug or not).
%[text] **Computer representation:** a table. SMILES is a string; it can be used in calculations only after it becomes a molecule object.
%[text] **Trap:** in RDKit an invalid SMILES does not raise an exception; None is returned (cookbook section 1). `emk.mol.isValid` turns this into a true/false value.
DB_FILE = "data/list/forensic_challenge.csv";
db = readtable(DB_FILE, "TextType", "string");
db.is_drug = double(db.is_drug);
nDb = height(db);
logInfo("Reference DB: %d entries (drugs %d, non-drugs %d)", nDb, sum(db.is_drug == 1), sum(db.is_drug == 0)); %[output:0973657d]
valid = arrayfun(@(s) emk.mol.isValid(s), db.SMILES);
logInfo("Check 1: %d invalid SMILES", sum(~valid)); %[output:529e92fe]
if any(~valid)
    error("c01:invalidSmiles", "The DB has invalid SMILES: %s", strjoin(db.ID(~valid), ", "));
end
%%
%[text] ## Section 2: Find duplicates of the same structure (canonical SMILES)
logSection("C01", "Section 2: Detect duplicates", "Stories L2"); %[output:9406a1ec]
%[text] **Meaning in chemistry:** the same molecule is the same molecule even when it is written differently.
%[text] **Computer representation:** converted to canonical SMILES, the same molecule gives the same string.
%[text] **Check:** with duplicates, the "take one out and query" test would put a copy of the query itself in first place.
mols = cell(1, nDb);
canon = strings(nDb, 1);
for i = 1:nDb
    mols{i} = emk.mol.fromSmiles(db.SMILES(i));
    canon(i) = string(py.rdkit.Chem.MolToSmiles(mols{i}));
end
[~, ~, g] = unique(canon);
dupGroups = find(accumarray(g, 1) > 1)';
for k = dupGroups %[output:group:8caf68e1]
    rows = find(g == k)';
    for r = rows
        logWarn("Duplicate: %s  %s  is_drug=%d", db.ID(r), db.Name(r), db.is_drug(r)); %[output:54890c3a]
    end
end %[output:group:8caf68e1]
logInfo("Check 2: %d groups of duplicated structures", numel(dupGroups)); %[output:2989208e]
%[text] **Notice:** one substance (caffeine) carries two classes, "drug" and "not a drug".
%[text] "Drug or not" is a label of use, not a property of the substance. Take care when using it as the correct answer for classification.
%%
%[text] ## Section 3: Two fingerprints and similarity matrices
logSection("C01", "Section 3: Fingerprints and similarity", "Stories L2"); %[output:60186f50]
%[text] **Meaning in chemistry:** a list of "which substructures a molecule has".
%[text] **Computer representation:** a vector of 0/1. Its meaning depends on how it is made.
%[text] - ECFP4: hashes the environment within 2 bonds of each atom (2048 bits); fine.
%[text] - MACCS: presence of 166 substructures fixed in advance; coarse. \
%[text] Tanimoto similarity = bits ON in both / bits ON in either (0 to 1).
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
        error("c01:badMatrix", "%s: the diagonal of the similarity matrix is not 1, or it is not symmetric", name);
    end
end
logInfo("Check 3: diagonal = 1 and the matrices are symmetric (both fingerprints)"); %[output:34a6bf8a]
%%
%[text] ## Section 4: Take entries out one at a time and query (the core check)
logSection("C01", "Section 4: Query with one entry left out", "Stories L2"); %[output:092cc788]
%[text] **Procedure:** treat entry i as "unknown" and find the single most similar one among the rest, excluding itself and identical structures (duplicates).
%[text] Count how often the class (is\_drug) of that first place agrees with the class of the unknown.
sameStructure = (g == g.');          % mask that excludes the entry itself and its duplicates
fpNames = ["ECFP4", "MACCS"];
topT = struct();
agree = struct();
for name = fpNames %[output:group:70ea4c4c]
    M = S.(name);
    M(sameStructure) = -Inf;
    [t, j] = max(M, [], 2);
    topT.(name) = t;
    agree.(name) = db.is_drug(j) == db.is_drug;
    logInfo("%-6s  class of first place agrees: %d / %d (%.0f%%)   median T of first place %.2f", ... %[output:0e7919c6]
        name, sum(agree.(name)), nDb, 100 * mean(agree.(name)), median(t)); %[output:0e7919c6]
end %[output:group:70ea4c4c]
%[text] **Note:** the chance level is the rate of "always betting on the majority" = max(fraction of drugs, fraction of non-drugs).
base = max(mean(db.is_drug == 1), mean(db.is_drug == 0));
logInfo("Check 4: always answering the majority class agrees %.0f%% of the time (only above this does it mean anything)", 100 * base); %[output:71f4809a]
%[text] With only 55 entries the agreement rate has a wide range (Wilson 95% interval).
%[text] The Wilson interval gives a reasonable confidence interval for a success rate even with few samples; it fits better near the ends (close to 0% or 100%) than the simple "rate +/- 1.96 \* standard error".
z = 1.96;
for name = fpNames %[output:group:7d6739ba]
    p = mean(agree.(name));
    ctr = (p + z^2 / (2 * nDb)) / (1 + z^2 / nDb);
    hw = z * sqrt(p * (1 - p) / nDb + z^2 / (4 * nDb^2)) / (1 + z^2 / nDb);
    logInfo("%-6s  95%% interval of the agreement rate: %.0f%% to %.0f%%", name, 100 * (ctr - hw), 100 * (ctr + hw)); %[output:33c997e6]
end %[output:group:7d6739ba]
%[text] **How to read:** the two intervals overlap widely. With this many entries we cannot say "MACCS is better". The lower end of the ECFP4 interval is close to the chance level.
figure("Name", "C01 distribution of the Tanimoto of first place"); %[output:9b83b02b]
tiledlayout(1, 2); %[output:9b83b02b]
for name = fpNames %[output:group:8720e195]
    nexttile; %[output:9b83b02b]
    histogram(topT.(name), 0:0.1:1);
    title(name + "  (median " + string(round(median(topT.(name)), 2)) + ")");
    xlabel("Tanimoto of first place"); ylabel("Count");
end %[output:group:8720e195]
%%
%[text] ## Section 5: Thresholds -- the line for "highly similar" differs between fingerprints
logSection("C01", "Section 5: Threshold and agreement rate", "Stories L2"); %[output:967f3f74]
%[text] The guide "T \>= 0.85 is highly similar" means different things for different fingerprints. In this DB the median T of first place is
%[text] 0.25 for ECFP4 and 0.60 for MACCS (Section 4), so the same value cannot be used.
%[text] Even for the same set of substances, the distribution of T differs with the fingerprint (figure in Section 4).
%[text] When we answer "there is a candidate" only above a threshold, the number of answers and the agreement rate change as follows.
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
disp(rows); %[output:3f103e74]
%[text] **How to read:** Answered = number of answers above the threshold. AgreeRate = fraction of them whose class agrees.
%[text] Raising the threshold reduces the number of answers. The choice depends on the purpose (avoid missing something, or avoid false reports).
%%
%[text] ## Section 6: Query a substance that is not in the DB (a limitation)
logSection("C01", "Section 6: A substance not in the DB", "Stories L2"); %[output:5485d018]
%[text] If the seized substance is not in the DB, the most similar entry is only "something that looks alike but is different".
%[text] Here we confirm that naproxen is not in the DB and then query it.
QUERY_SMILES = "COc1ccc2cc(ccc2c1)C(C)C(=O)O";   % naproxen
qMol = emk.mol.fromSmiles(QUERY_SMILES);
qCanon = string(py.rdkit.Chem.MolToSmiles(qMol));
if any(canon == qCanon)
    error("c01:queryInDb", "The queried substance is in the DB. Choose another substance");
end
logInfo("Check 5: the queried substance is not in the DB"); %[output:038a0818]
qFp.ECFP4 = emk.fingerprint.morgan(qMol, Radius=2, NBits=2048);
qFp.MACCS = py.rdkit.Chem.MACCSkeys.GenMACCSKeys(qMol);
dbFp.ECFP4 = fpEcfp;
dbFp.MACCS = fpMaccs;
for name = fpNames %[output:group:44aefdc0]
    t = zeros(nDb, 1);
    for i = 1:nDb
        t(i) = double(py.rdkit.DataStructs.TanimotoSimilarity(qFp.(name), dbFp.(name){i}));
    end
    [ts, order] = sort(t, "descend");
    top3 = order(1:3);
    logInfo("Top 3 for %s:", name); %[output:7b463377] %[output:95d61325]
    for k = 1:3
        logInfo("  %d. %-18s T=%.2f  is_drug=%d", k, db.Name(top3(k)), ts(k), db.is_drug(top3(k))); %[output:0a7c91de] %[output:83d3a548]
    end
end %[output:group:44aefdc0]
%[text] **How to read:** if T is low, the answer is "the DB has nothing close".
%[text] Do not read the name in first place as the "true identity".
%%
%[text] ## Section 7: Summary
logSection("C01", "Section 7: Summary", "Stories L2"); %[output:77c05141]
logInfo("1. Structural similarity narrows down candidates; it is not identification. Confirmation needs retention time, accurate mass and MS/MS."); %[output:0ec392ed]
logInfo("2. If the query is in the DB, T=1.0 is a matter of course. Performance shows only with the leave-one-out check."); %[output:66400f3f]
logInfo("3. The threshold for 'highly similar' depends on the fingerprint. Do not use one value for ECFP4 and MACCS."); %[output:58b4e9f6]
logInfo("4. Duplicated structures and contradicting labels (drug or not) can be found by checking canonical SMILES."); %[output:842a2a78]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:1ea95a00]
%   data: {"dataType":"text","outputData":{"text":"[09:41:48][INFO]  --- C01 | Section 0: Setup  [Stories L2] ---\n","truncated":false}}
%---
%[output:17c4a5f1]
%   data: {"dataType":"text","outputData":{"text":"[09:41:48][INFO]  initPython: Python 3.14 already active (Status: Loaded) -- skipping.\n","truncated":false}}
%---
%[output:3c5d94b6]
%   data: {"dataType":"text","outputData":{"text":"[09:41:48][INFO]  C01: setup complete\n","truncated":false}}
%---
%[output:876f0d4c]
%   data: {"dataType":"text","outputData":{"text":"[09:41:48][INFO]  --- C01 | Section 1: Read and check the reference DB  [Stories L2] ---\n","truncated":false}}
%---
%[output:0973657d]
%   data: {"dataType":"text","outputData":{"text":"[09:41:48][INFO]  Reference DB: 55 entries (drugs 25, non-drugs 30)\n","truncated":false}}
%---
%[output:529e92fe]
%   data: {"dataType":"text","outputData":{"text":"[09:41:50][INFO]  Check 1: 0 invalid SMILES\n","truncated":false}}
%---
%[output:9406a1ec]
%   data: {"dataType":"text","outputData":{"text":"[09:41:50][INFO]  --- C01 | Section 2: Detect duplicates  [Stories L2] ---\n","truncated":false}}
%---
%[output:54890c3a]
%   data: {"dataType":"text","outputData":{"text":"[09:41:53][WARN]  Duplicate: FC017  CAFFEINE  is_drug=1\n[09:41:53][WARN]  Duplicate: FC054  caffeine  is_drug=0\n","truncated":false}}
%---
%[output:2989208e]
%   data: {"dataType":"text","outputData":{"text":"[09:41:53][INFO]  Check 2: 1 groups of duplicated structures\n","truncated":false}}
%---
%[output:60186f50]
%   data: {"dataType":"text","outputData":{"text":"[09:41:53][INFO]  --- C01 | Section 3: Fingerprints and similarity  [Stories L2] ---\n","truncated":false}}
%---
%[output:34a6bf8a]
%   data: {"dataType":"text","outputData":{"text":"[09:42:03][INFO]  Check 3: diagonal = 1 and the matrices are symmetric (both fingerprints)\n","truncated":false}}
%---
%[output:092cc788]
%   data: {"dataType":"text","outputData":{"text":"[09:42:03][INFO]  --- C01 | Section 4: Query with one entry left out  [Stories L2] ---\n","truncated":false}}
%---
%[output:0e7919c6]
%   data: {"dataType":"text","outputData":{"text":"[09:42:03][INFO]  ECFP4   class of first place agrees: 40 \/ 55 (73%)   median T of first place 0.25\n[09:42:03][INFO]  MACCS   class of first place agrees: 46 \/ 55 (84%)   median T of first place 0.60\n","truncated":false}}
%---
%[output:71f4809a]
%   data: {"dataType":"text","outputData":{"text":"[09:42:03][INFO]  Check 4: always answering the majority class agrees 55% of the time (only above this does it mean anything)\n","truncated":false}}
%---
%[output:33c997e6]
%   data: {"dataType":"text","outputData":{"text":"[09:42:03][INFO]  ECFP4   95% interval of the agreement rate: 60% to 83%\n[09:42:03][INFO]  MACCS   95% interval of the agreement rate: 72% to 91%\n","truncated":false}}
%---
%[output:9b83b02b]
%   data: {"dataType":"image","outputData":{"dataUri":"data:image\/png;base64,iVBORw0KGgoAAAANSUhEUgAAAjAAAAFRCAYAAABqsZcNAAAQAElEQVR4Aezdva4c15oe4MJcg0JGW4EyAoooQMCOdAcEBJBKHBhQ4ICwAMK3YIERQ9+AMl6BYwc7cOTMAaOdOHI26QxfDj9qqVjdu7u6uuvvGZzvrL+qVWs9q6rPR50z0r\/8m\/8jQIAAAQIECKxM4F86\/0eAAAECBAicKeDyuQUkMHOfgOcTIECAAAECZwtIYM4mcwMBAgTmF7ACAnsXkMDs\/Q2wfwIECBAgsEIBCcwKD82SCcwvYAUECBCYV0ACM6+\/pxMgQIAAAQIjBCQwI9DcMr+AFRAgQIDAvgUkMPs+f7snQIAAAQKrFJDAjDo2NxEgQIAAAQJzCkhg5tT3bAIECBAgsCeBCfcqgZkQ01QECBAgQIDAbQQkMLdx9hQCBAgQmF\/ACjYkIIHZ0GHaCgECBAgQ2IuABGYvJ22fBAjML2AFBAhMJiCBmYzSRAQIECBAgMCtBCQwt5L2HALzC1gBAQIENiMggVnZUd7d3XX9aLfQjrX9qbdjVU9\/otpVpq8fGev3HWufe\/2xudqxdt623l4ztp75Eofuz1iiHU+7jRpLX9WVBKYQOPRODfWnLzH03PRXnDte91U5dP+hvtxzaOyS\/nbetn7JnHVv5ktUu19mLNH299vtmPp0AhKY6SxvNtPHjx+7NurB+Wja\/rRrrMp2PPXqT5l2Rf\/efjvXnx1XuCHrnWra7DHzJVLvz5u+jCVSb8fTV9H2qxOYWqD\/7vXbTz0v19e7mjLt9p6001+Rdo2nXv1Vpq\/Gl1BmXVOtI3vLfInU+\/OmL2OJ1Pvj2tcVkMBc1\/dms+fjyUfUPjDt9Ld9t6rnuXn+rZ63xOdk\/3FY4tqsadsCee\/y\/iVSr92mnr5qp0w7\/amnTDv1irTTX+1+mfF+31A7c5x67dD9S+9r95Z69rv0Na99fXtKYNZ+VqPWnw9p1I1XuKk+6JSJPKLK1BNpV6RdUX0pqy9l2069ImOJtKusetpj4phl5k6Mmdc9BM4RyHtY71rKtM+5f+jap+ao8ZR55tAcY\/pqrpSJzFFl6om0K9KuqL6U1ZeybadekbFE2lVWPe2xkTkSY+9333gBCcx4u9nuzMdSce4i6r6U\/XvTV5EfqhpPX9uu\/jFlO1fVU2aulHlORdpD\/ekbirovZd2b61JPXyL19E0dmTtxrfmnXq\/5CIwVqPc873pi7Dx1X+bInGlXPWXbznjiUH+uHYrcU1H35rrUh\/ozdm5MNc+5z73t9ct8mgRmmedydFX1waQ8euGnwXyon4qv\/8o9FV87v1SqP+WXrsmLdu62Xg\/Keiuq79Sy7kvZ3jP0nHb83Hrmb+ds6+fO5XoCUwvk\/cycKRNVT3ko6rpTx\/POVzx176E5qz\/zDNWrL\/NXVN+pZd2Xsr2nfWbbr74uAQnMus5rttXWD0CV11pIfljaOPU5WdeY+06dv66r51Q7ZfpSCgK3Esi7nvcu5dAz09\/G0DVj+vLMMfddck\/20capc2WtY+47dX7XzS8ggZn\/DCZZQT7UfLDtZGmnv+0bU88cidxbZerHItfl+ceueWrs0vufmv\/c8awn+zr1vnOvP3Ve1xEYK5D3N+9le3\/a6U9fyrRTr0g7\/dUeW2aOzDX2\/tx36f2Z4xaRdWa\/t3jWnp8hgVnh6efjaKO2kA+m7U+7xtZQZr1D6+\/3D+3llGuG7mv72jlSr7Gsqa2nnai+XJt2IvXqV25FYJn7GPuu5b68qxVptztMu8ZSpl3jqaevjfTV+NRl5h56Vr9\/6LmnXDN0X9vXzpF6jWVNqacv9UTq6RO3E5DA3M56kiflI+lHO3E71vannrGUQ3FsrK4\/5Zq6NmWuz4edeiLtlIlj9Ywlcl1F2m20\/W29f03aNZ6y305fGxlP9PvSTn8b6auo\/mpn3+mrtpLAFAKH3qm2v63XM\/t9aVfUNW1ZYynb\/tTT10b6To3cl2+jrk\/7lHquS9S1KdNuI32J9KVMpN5G9aWsyHjVh8qMJ9qxtp16osazv7Zd\/crpBXaVwOTFSrSMabfRjqlfLrDXD3nKfV9+CmaIQH3nqVdUX5XVr7yewNa\/ja3v73pvxvkz7yaByQ9UXqxE6i1V+irafnUCBLYhkG++vvHU211Vf8q2X50AgWUL7CaBOXYM+UFLHLtmv2N2TmDbAvn2E9vepd0R2J7AbhKYY3+6ylji0I\/Y4+NjJxis+R3Y3k\/XeTvK933ojowlfP++8TV\/48fWfujdX3v\/4hOYqYHzI5Ufq5q3rVdfW+alePv2bXd\/fy8YrPYdePXq1eckvH2391j3\/fsd2+Nv+Va\/\/10lMP0fr\/yApy\/loUgC8\/Dw0L17967766+\/vok3b958vvXQ+NA9+v525Pe3xdj34inDjOcd\/vyi7vjf8q33\/8CSvmMkvv\/L389j73Xezfj7\/RzvfMTw839eZXyr3\/+uEph8KPnBSqSeyA9a2onU0zcUL1686H766adv4uXLl11ekJRD4\/q+NWtN4sbvuFHrNVR\/yjDv7tA7vce+fOeJ2nu++bQTqVd\/v4zhGPuhe\/T9\/b4\/9e6y+tvqkMVThnl3++\/zVtq7SmDyA1XRHuBQXzt+rP7s2bPPCcyxa4wdFuB32ObUEYanSdV3nrK9I+1E23dqnf0RqROG+J2A9MQlezbcVQLzxHtgmAABAgQIEFiJgARmJQdlmQQInCXgYgIENi4ggdn4AdseAQIECBDYooAEZounak\/zC1gBAQIECFxVQAJzVV6TEyBAgAABAtcQkMBcQ3X+Oa2AAAECBAhsWkACs+njtTkCBAgQILBNgeskMNu0sisCBAgQIEBgIQISmIUchGUQIECAAAECpwtIYE63ciUBAgQIECCwEAEJzEIOwjIIECAwv4AVEFiPgARmPWdlpQQIECBAgMAXAQnMFwgFAQLzC1gBAQIEThWQwJwq5ToCBAgQIEBgMQISmMUchYXML2AFBAgQILAWAQnMWk7KOgkQIECAAIGvAhKYrxTzV6yAAAECBAgQOE1AAnOak6sIECBAgACBBQk0CcyCVmUpBAgQIECAAIEjAhKYIziGCBAgQIDAkwIumEVAAjMLu4cSIECAAAEClwhIYC7Rcy8BAgTmF7ACArsUkMDs8thtmgABAgQIrFtAArPu87N6AvMLWAEBAgRmEJDAzIDukQQIECBAgMBlAhKYy\/zcPb+AFRAgQIDADgUkMDs8dFsmQIAAAQJrF5DAXHqCC7j\/8fGxuyQWsAVLIECAAAECZwlIYM7iWt7FSVzevn3b3d\/fj45Xr159ToCWtzsrIkCAAIGtCly6LwnMpYIz358E5uHhofvx1z+6n3\/\/8+z44Zffutw\/8zY8ngABAgQInCUggTmLa7kXf3f3vBsV3z9f7qasjAABAlcTMPHaBSQwaz9B6ydAgAABAjsUkMDs8NBtmQCB+QWsgACBywQkMJf5uZsAAQIECBCYQUACMwO6RxKYX8AKCBAgsG4BCcy6z8\/qCRAgQIDALgUkMLs89vk3bQUECBAgQOASAQnMJXruJUCAAAECBGYR2GkCM4u1hxIgQIBATyB\/M85Lozel5k4EJDA7OWjbJECAwNIEkrhc+o9CyT9GxT8O5YYnu6BHSWAWdBiWQoAAgT0JJIHJP8pk7D8KJf\/4FP84lD29Mf\/cqwTmnx5aBAgQIHBjgTP+MSjf\/iNT\/ONQbnxay3mcBGY5Z2ElBAgQIECAwIkCEpgToVxGgACBDgEBAosRkMAs5igshAABAgQIEDhVQAJzqpTrCMwvYAUECBAg8EVgVwnM3d1dl\/iy969F+iq+dqoQILApgUPfePWn3NSGbYbAxgV2k8Dkx+njx49dIvU619TTV5F2jSl7ApoEViqQ73roG2\/7M572Srdo2QR2J7CbBObSk83fr+DSOdxP4NYC3ttpxDlO42iW2wps\/b1dUwJz0cnnT1eXTPD69evu\/fv3l0zhXgI3F\/jw4UOXd\/fmD17YA33\/CzsQy7mJwNa\/\/90kMPW25C8Rj\/kxe\/fuXffy5cuaRklgFQJ5Z9+8ebOKtd5ikb7\/Wyh7xlIE\/v7+l7KiadexqwRm7I9XyF+8eNE9e\/YsVUFgNQJ5Z\/PurmbBV1yo7\/+KuKZepMDWv\/9dJTB5w\/Ijlkg9kb8ak3ZF2ukXBAhsT6C+89pZvvfqS5l2jSmnEzATgWsI7CqByY9TRYtZfSnbfnUCBLYjkO+7ot1V9aVs+9UJEFi2wK4SmGUfhdURIHAdAbMSILBFAQnMFk\/VnggQIECAwMYFJDAbP2Dbm1\/ACggQIEBgegEJzPSmZiRAgAABAgSuLCCBuTLw\/NNbAQECBAgQ2J6ABGZ7Z2pHBAgQIEBg8wJXT2A2L2iDBAgQIECAwM0FJDA3J\/dAAgQIECDwpIALnhCQwDwBZJgAAQIECBBYnoAEZnlnYkUECBCYX8AKCCxcQAKz8AOyPAIECBAgQOBbAQnMtyZ6CBCYX8AKCBAgcFRAAnOUxyABAgQIECCwRAEJzBJPxZrmF7ACAgQIEFi0gARm0cdjcQQIECBAgMCQgARmSGX+PisgQIAAAQIEjghIYI7gGCJAgAABAgSWKTCcwCxzrVZFgAABAgQIEPgsIIH5zODfCBAgQIDA5QJmuJ2ABOZ21p5EgAABAgQITCQggZkI0jQECBCYX8AKCOxHQAKzn7O2UwIECBAgsBkBCcxmjtJGCMwvYAUECBC4lYAE5lbSnkOAAAECBAhMJiCBmYzSRPMLWAEBAgQI7EVAArOXk7ZPAgQIECCwIQEJzISHaSoCBAgQIEDgNgISmNs4ewoBAgQIECAwLDCqVwIzis1NBAgQIECAwJwCEpg59T2bAAECBOYXsIJVCkhgVnlsFk2AAAECBPYtIIHZ9\/nbPQEC8wtYAQECIwQkMCPQ3EKAAAECBAjMKyCBmdff0wnML2AFBAgQWKGABGaFh2bJBAgQIEBg7wISmL2\/AfPv3woIECBAgMDZAhKYs8ncQIAAAQIECMwtIIGZ+wQ8nwABAgQIEDhbQAJzNpkbCBAgQIAAgbkFJDBzn4DnEyBAgAABAmcLSGDOJnMDAQIECMwvYAV7F5DA7P0NsH8CBAgQILBCAQnMCg\/NkgkQmF\/ACggQmFdAAjOvv6cTIECAAAECIwQkMCPQ3EJgfgErIECAwL4FJDD7Pn+7J0CAAAECqxTYVQJzd3f3zSGlr41vLtAxKKCTwNoE8p3315y+Nvrj2gQILFdgNwlMfqQOHcPHjx+7ikPX6CdAYL0Cvv\/1np2VEzgksNIE5tB2DvcnQTk0mh+3xKHx9D8+PqYQBFYl4L39j+Py\/f+Hw5b\/Pe\/62NiqSzy2urfsazcJTDZ7KPLjljiWxLx+\/bp7\/\/79oSn0E1ikwIcPH7q8u4tc3EIWlW8\/4ftfyIGMXEbe8\/v7+25MvHr1qtvif9gPfv8jfZd42+4TmPxwnXIw7969616+fHnKpa4hsBiBvLNv3rxZzHqWthDf\/9JOZPx6fvz1HrEn6gAAEABJREFUj+7n3\/88O3745bfu4eFh\/IMXfOfWv\/\/dJzDH\/tTVvpcvXrzonj171napE1i8QN7ZvLuLX+hMC\/T93xz+ag\/87u55Nyq+f361Nc098da\/\/90nMPkTWH7EEqnP\/cJ5PgECtxPIN59vP5H67Z7sSQQIXCqwqwTm0A9U+hOXYrqfAIHlCnz+xgeWl\/7EwJAuAgQWLLCrBGbB52BpBAgQIECAwBkCEpgzsFxK4EIBtxMgQIDARAISmIkgTUOAAAECBAjcTkACczvr+Z9kBQQIECBAYCMCEpiNHKRtECBAgACBPQncMoHZk6u9EiBAgAABAlcUkMBcEdfUBAgQIEDgcgEzDAmsOoHJ33yqv6mhvv412gQIrF9g6Fsf6lv\/Tu2AAIEhgVUmMPmRSmRDKdvwN6SKiiCwXYH63rPDqlfp+4\/K9GFGAksUWGUCkx+pREBTtpE+QYDAdgXqe88Oq15l+gQBAvsQWGUCU0eTH62qKwkQ2KrA8L58\/8MuegnsRWDVCUwOqf7ScVumXxAgsH2B9ruv+vZ3bYcECERg1QlMfrDyp7B+ZGOCwFQC5lmmgO9\/mediVQRuJbDqBOZWSJ5DgAABAgQILEtg1QlM\/spL\/hS2LNKpV2M+AgSGBHz\/Qyr6COxHYNUJTCUvKdvYz\/HZKYH9CuSbz+5TtpE+QYDA9gWeTGCWTJA\/gQ3FktdsbQQITCMw9O2nb5rZzUKAwNIFVp3AtH\/qautLR7c+AgQuF2i\/+bZ++cxmIDCJgEmuLLDqBCZ\/2mojVmmnFAQIbFsg33ob2W3aKQUBAtsXWHUC0z+e\/HjlT2L9fm0CBLYv4PvvnbEmgY0LbCqB2fhZ2R4BAgQIECDwRWDVCUz+aks\/8qewL3tTECAwn8DVn9z\/9tP2\/V+d3QMILEZg1QlMfqz6sRhZCyFA4KoC\/W8\/7as+0OQECCxKYNUJTCTzp6420icIdAh2IdB++6nvYtM2SYDAZ4FVJzD5wcqfutpI3+ed+TcCBDYtkG+9\/fZTT9+mN21zBAh8FVh1AvN1F8urWBEBAgQIECBwRQEJzBVx9zL14+Njd0nsxck+CRAgQOApgdPHV53A1F8yzl82rkjf6dt35aUCSVzevn3b3d\/fj45Xr159ToAuXYv79yWQb72++yrTty8FuyWwX4FVJzA5tvxgtZE+cTuBJDAPDw\/dj7\/+0f38+59nxw+\/\/Nbl\/tut2JO2JNB++6lvaW\/2Mo+Ap65HYLUJTP7EVcypJ6qtvL3Ad3fPu1Hx\/fPbL9YTVy\/Qfu+pJ1a\/KRsgQOAsgVUmMPmxav+0lXoi\/Wft3sUECKxOIN95vvdaeOqJ9FffeksrJ0DgVIHVJTD5kcqP1dAG05\/xoTF9BAisXyDfd77zoZ2kP+NDY\/oIENiewOoSmO0dgR0RWI6AlRAgQGAtAhKYtZyUdRIgQIAAAQJfBVaXwBz7y8T5y8cZ\/7o7lZUJWC6B4wL5vvOdD12V\/owPjekjQGB7AqtLYHIE+ZHKj1U\/0p9xQYDAdgXynfe\/\/bTTv91d2xkBAn2BVSYw2UR+rPqR\/kvCvQQIrEOg\/+2nvY6VWyUBAlMJrDaBmQrAPAQIECBAgMBFArPcLIGZhd1DCRAgQIAAgUsEJDCX6LmXAAECBOYXsIJdCkhgdnnsNk2AAAECBNYtIIFZ9\/lZPQEC8wtYAQECMwhIYGZA90gCBAgQIEDgMgEJzGV+7iYwv4AVECBAYIcCEpgdHrotEyBAgACBtQvsKoHJ361z6MDSXzE0ru+ogEECqxDINz600PRXDI3rI0BgmQK7SWDyAzV0BOnP38WzIu2h6\/QRILBegUPfdfrr20+Z9np3aeUE9iWw\/gTmxPPKj9OJl7qMAIGNCfj+N3agtkPgk8BuEphPe73oX4+Pjxfd72YCcwh4b6dR5ziNo1luK\/DUe3vb1Uz\/NAnMiaavX7\/u3r9\/f+LVLiOwDIEPHz50eXeXsZr1riKGvv\/1nt9eV771718Cc+Kb\/e7du+7ly5cnXu0yAssQyDv75s2bZSxmxavw\/V\/j8Mx5bYGtf\/+7T2Dy343nf7hXkfbQS\/XixYvu2bNnQ0P6CCxWIO9s3t3FLnDmheV7r28\/ZdpDS4phLIfG9BFYqkDe2by7S13fpevaVQJz6Mcp\/RWXgrqfAIFlCuQbb1dW9fRXVJ+SAIHlC+wqgVn+cVghAQIECBAgcIqABOYUJdcQmFzAhAQIECBwiYAE5hI99xIgQIAAAQKzCEhgZmGf\/6FWQIAAAQIE1iwggVnz6Vk7AQIECBDYqcBMCcxOtW2bAAECBAgQmERAAjMJ42WT5G\/3PDYue7K7CRAgQGBVAhb7VUAC85VinkoSl\/\/8X\/5rd39\/PyrytzifZ+WeSoAAAQIE5hOQwMxn\/\/nJSWD+7\/\/5392Pv\/7R\/fz7n2fHD7\/89nke\/0aAAIEbCHgEgcUISGAWchTf3T3vRsX3zxeyA8sgQIAAAQK3E5DA3M7akwgQuFTA\/QQIEPgiIIH5AqEgQIAAAQIE1iMggVnPWVnp\/AJWQIAAAQILEZDALOQgLIMAAQIECBA4XUACc7rV\/FdaAQECBAgQIPBZQALzmcG\/ESBAgAABAmsSOCeBWdO+rJUAAQIECBDYsIAEZsOHa2sECBAgsAQBa7iGgATmGqrmJECAAAECBK4qIIG5Kq\/JCRAgML+AFRDYooAEZounak8ECBAgQGDjAhKYjR+w7RGYX8AKCBAgML2ABGZ6UzMSIECAAAECVxaQwFwZ2PTzC1gBAQIECGxPQAKzvTO1IwIECBAgsHkBCczVj9gDCBAgQIAAgakFJDBTi5qPAAECBAgQuFzgiRkkME8A7WX48fGxGxN78bFPAgQIEFiWgARmWecx22pev37d3d\/fnx25b7ZFezABAgSuJ2DmhQtIYBZ+QLda3o+\/\/tH9\/PufZ8cPv\/x2qyV6DgECBAgQ+CoggflKse\/Kd3fPu1Hx\/fN9w9k9gWsJmJcAgaMCEpijPAYJECBAgACBJQpIYJZ4KtZEYH4BKyBAgMCiBSQwiz4eiyNAgAABAgSGBCQwQyr65hewAgIECBAgcERAAnMExxABAgQIECCwTAEJzPC56CVAgAABAgQWLCCBWfDhWBoBAgQIEFiXwO1WK4G5nbUnESBAgAABAhMJSGAmgjQNAQIECMwvYAX7EZDA7Oes7ZQAAQIECGxGQAKzmaO0EQIE5hewAgIEbiUggbmVtOcQIECAAAECkwlIYCajNBGB+QWsgAABAnsRkMDs5aTtkwABAgQIbEhAArOhw5x\/K1ZAgAABAgRuI7D7BObu7q5r4zbsnkKAwBIE2m8\/9SWsyRoIEDhNYFMJzGlb\/vaqjx8\/dhXfjuohQGDLAvXtp9zyPu2NwNYEJDCfTjR\/8kp8qvoXAQI7E8i3n9jZtm2XQCuwyroE5tOx5U9eiWM\/Yo+Pj5+u9C8C6xLw3j59Xvn2E77\/p62Grsg7NjaG5purb+weprjvWnvO2q419xLm3X0Ckx+uUw7i9evX3fv370+51DUEFiPw4cOHLu\/uYha0sIX4\/i87kPwH5Nu3b7v7+\/tR8fXdvGwZk9ydtYzdx6X3vXr1qovlJBtpJtn697\/7BObYn7qa96B79+5d9\/Lly7ZLncDiBfLOvnnzZvHrnGuBvv\/L5PMfug8PD92Pv\/7R\/fz7n2fHD7\/8dtkCJrz70j1ccn8MJ9zK16m2\/v3vPoHJn8DyI5ZI\/evJ9yovXrzonj171uvVJLBsgbyzeXeXvcr5Vpdv\/u7u7vP\/J2Lqh1YSw1geGt97\/3d3z7tR8f3zxdCNWn\/2\/WUPl95\/DYi8s3l3rzH3EubcfQKTQ8gPVyJ1QYDAvgTy7Sf2tWu7JbB+AQnM+s\/QDtYuYP0ECBAgcLaABOZsMjcQIECAAAECcwtIYOY+gfmfbwUECBAgQGB1AhKY1R2ZBRMgQIAAAQLzJzDOgAABAgQIECBwpoAE5kwwlxMgQIAAgSUI7H0NEpi9vwH2T4AAAQIEVigggVnhoVkyAQIE5hewAgLzCkhg5vX3dAIECBAgQGCEgARmBJpbCBCYX8AKCBDYt4AEZt\/nb\/cECBAgQGCVAhKYVR6bRc8vYAUECBAgMKeABGZOfc8mQIAAAQIERglIYEaxzX+TFRAgQIAAgT0LSGD2fPr2ToAAAQIEViowMoFZ6W4tmwABAgQIENiEgARmE8e4\/k08Pj52l8T6BeyAAIFdCBzYpN+\/AzBHuiUwR3AM3U7g9evX3f39\/eh49erV5wTodiv2JAIECEwncMlv4F5\/\/yQw071\/ZrpA4Mdf\/+h+\/v3PUfHDL791Dw8PFzzdrQR2I2CjCxUY+xu4598\/CcxCX+a9Leu7u+fd6Pj++d647JcAgY0J+P07\/0AlMOebuYMAgbEC7iNAgMBEAhKYiSBNQ4AAAQIECNxOQAJzO2tPml\/ACggQIEBgIwISmI0cpG0QIECAAIE9CUhgbnnankWAAAECBAhMIiCBmYTRJAQIECBAgMC1BIbmlcAMqegjQIAAAQIEFi0ggVn08VjcOQL+VtznaLmWAIHTBVy5RAEJzBJPxZpGCfhbcY9icxMBAgRWKSCBWeWxWfSQgL8V95CKvi0I2AMBAt8KSGC+NdGzUgF\/K+6VHpxlEyBAYISABGYEmlsI7EvAbgkQILA8AQnM8s7EiggQIECAAIEnBCQwTwAZnl\/ACggQIECAQF9AAtMX0SZAgAABAgQWLyCBefKIXECAAAECBAgsTUACs7QTsR4CBAgQILAFgSvvQQJzZWDTEyBAgAABAtMLSGCmNzUjAQIEViOw4X8Ex2rOwELHCUhgxrm5iwABAqsXSPLy9u3b7v7+flTkH9+xegQbWK2ABGa1R2fhBAgsWmAFi0sC8\/Dw0F3yj+FYwTYtcaMCEpiNHqxtESBA4FQB\/xiOU6VctyQBCcySTsNaCEwnYCYCBAhsWkACs+njtTkCBAgQILBNAQnMNs91\/l1ZAQECBAgQuKKABOaKuKYmQIAAAQIEriOw1QTmLK27u7uu4qwbXUyAwOoF6ttPufrN2ACBHQnsPoHJj9bHjx+7irTPOf\/8vyG+f\/++S3nOfa4lMJVA3j3v4DjNfO\/17adM+5yZ2J+j5dp1CKxnlbtPYE49qvxQHYr6D49D48f66\/n\/+v\/\/Xzcm9n5\/zKYyOHZOSx879g6Wj3K8wLHzP2Z\/7L4ljJVIvqMxMff9WfPca1jK8w+9T7W+LZYSmCdO9dmzZ92LFy+6\/B0nh\/5ulenPFCmHxp\/qy325\/3\/9j\/\/W\/c\/\/\/p\/Ojty35\/tjNpVBzuKp81rieNaddyDl0PrSn3c473KuE6cLxCx2MTxkm9kOjQ\/ds6S+rDvrzzeUb+ncyH1T37+2NcxtUM\/PWQ69W+nPO5x3OWe1pZDAPHGaOfR37951f\/31l2Cw2ncg7\/ATr7rhAQHfv9+9Lfz2b\/X7l8AM\/Gj1u\/Ij9tNPP3WCwVrfgbzD\/dVqGwAAAAbbSURBVPdae0jg277YrfXcrdtvVt6BvMPfvtnr79l9AlP\/w738j\/cSaa\/\/WO2AAIFTBPK957uvSPuU+1xDgMD8ArtPYHIE+dGqSFsQmEvAc28vUN9+yts\/3RMJEBgrIIEZK\/fpvvpTW8pPTf86QSBWFf3Lq7\/K\/rj2sEC8hkf0XlMg7hXXfM6W5i6vlP19pa+N\/rj2sEDMhke23yuBGXnGeWnyJ7aKtEdOtaDbrruUGJVXyrT7T0x\/RX9M+1uBIcNvr9IztUDc6z1NmfbUz9jafDGKVUXa\/T3WWMr+mPa3AkOG31613R4JzHbPdpU7yweZWOXiZ1i0H\/oZ0D3yagL59hNXe8DGJt7797+oBGZj75btjBDIB5nwIzYCzy0EVi6Qbz\/h+1\/5Qd5o+RKYG0F7zNMC+eF6+ipXECCwRQHf\/0WnusubJTC7PPZlbtqfupZ5LlZF4BYCvv9bKG\/rGRKYkeeZPy3kg6tIe+RUu7ktRuWVMu3afLVTJtqxukZJYCkCeT\/znlakvZS1zbKOEx4ao\/JKmXbdVu2UiXasrlES6AtIYPoiZ7TzkVWccduuLy2vlC1EtVMm2jH14wK8jvtcazTuFdd6xtbmLa+U7d6qnTLRjqkfF9izlwTm+LthlACB5QtYIQECOxSQwOzw0G2ZAAECBAisXUACs\/ATzH8ffCjGLD1zjbnvFvc8tbZ2vK1fe21PPuvaCzD\/bgXy7h2KMSiZa8x9t7jnqbW142392mu75bOuvZetzS+BWfiJ5r\/frMhSq54y7XNj7H3950z9UWe+Y2vrjx+7tr\/WameOqisJrEEg73lF1lv1lGmfG2Pv6z9n6m8p8x1bW3\/82LX9tVY7c1RduQ0BCcz6z9EOCBAgQIDA7gQkMCs\/8vypoqK2knbqKROpV7TtqqdM5JoqU0+kXZF2Iu22rHr6E2kfioxX1DVpp15l6m1Uf5UZq3q\/rLH0J9JOVL3K9LWR\/jbasbZ+6Jpz+9s51QmMFRh679KX+VImUq9o21VPmcg1VaaeSLsi7UTabVn19CfSPhQZr6hr0k69ytTbqP4qM1b1fllj6U+knah6lelrI\/1ttGNt\/dA15\/a3c6qPF7g8gRn\/bHdOIJC\/lFqRj6imTH2ov8arrOvSrnrKtt2fJ+2MV5nrU69IO+P9SH9dkzLtXJN6W6bexlPjmaeuqXraibQzV+ptmXo\/ck1F3XfKNbm27kuZdu5LmXZF2ukXBKYSqHcrZft+pZ6+ROqHnpexXJPxqqds2xlPVH\/qGa8y\/alXpJ3xfqS\/rkmZdq5JvS1Tb+Op8cxT11Q97UTamSv1tky9H7mmou475ZpcW\/elTDv3pUy7Iu30i+kEJDDTWc4yUz6KinYB+Wja9qF6e11bP3T9Evvbdacej1pn2lWfoszcFYfma59Z16Y8dL1+AmMF8l5VtHO072Db36+317X1\/nVLbrfrTj0etd60qz5FmbkrDs3XPrOuTTl0vb7LBCQwl\/nNenc+inwsFbMuZkEPj0dsElMuK\/Nl7opT5q5rqzzlHtcQOEVgzPt4yrxrvybfWmwSU+4l82XuilPmrmurPOUe15wuIIE53cqVKxDIj0yWWT8Y1U7freLQMw\/132pdnkPgnwLba9U35vvf3tkO7UgCM6Sykr58pPlgK6Zedn\/+tOsZqee5aVc97UTa6e9H+jNekXb\/mkvbmbPmT5l2zZl6+qrdLzNWkWv74+mr8ZQ13u9PO2Mpc11F2ukXBKYQyPtU71bKKeZs5+jPn3aNp17PrHraibTrurZMf8Yr0m7Hp6hnzpo\/Zdo1b+rpq3a\/zFhFru2Pp6\/GU9Z4vz\/tjKXMdRVpp19MJyCBmc7y6jMNfQDpayOLSDtlRdseU889iZqvyrYv9YoaHyrrmpTteL\/djqXeH692lbmmIn0V1Vdl+qveLzNW0Y6lr9qptzHUX30ph65Nv+g6BucJ5F3q35G+NjKedsqKtj2mnnsSNV+VbV\/qFTU+VNY1KdvxfrsdS70\/Xu0qc01F+iqqr8r0V71fZqyiHUtftVNvY6i\/+lIOXZt+MY2ABGYaR7MQIECAAAECNxSQwNwQ26OWJPDPteRPSv\/s0SJAYC8Cvv91nrQEZp3nZtUECBAgQGDXAhKYmY7fYwkQIECAAIHxAhKY8XbuJECAAAECBG4r8PVpEpivFCoECBAgQIDAWgQkMGs5KeskQIAAgfkFrGAxAhKYxRyFhRAgQIAAAQKnCkhgTpVyHQECBOYXsAICBL4ISGC+QCgIECBAgACB9QhIYNZzVlZKYH4BKyBAgMBCBCQwCzkIyyBAgAABAgROF5DAnG7lyvkFrIAAAQIECHwW+HcAAAD\/\/xY\/1E0AAAAGSURBVAMAL897O6kATGIAAAAASUVORK5CYII=","height":337,"width":560}}
%---
%[output:967f3f74]
%   data: {"dataType":"text","outputData":{"text":"[09:42:03][INFO]  --- C01 | Section 5: Threshold and agreement rate  [Stories L2] ---\n","truncated":false}}
%---
%[output:3f103e74]
%   data: {"dataType":"text","outputData":{"text":"    Fingerprint    Threshold    Answered    AgreeRate\n    ___________    _________    ________    _________\n\n      \"ECFP4\"         0.3          24        0.79167 \n      \"ECFP4\"         0.5           5            0.6 \n      \"ECFP4\"         0.7           0            NaN \n      \"ECFP4\"        0.85           0            NaN \n      \"MACCS\"         0.3          55        0.83636 \n      \"MACCS\"         0.5          49        0.81633 \n      \"MACCS\"         0.7          13        0.84615 \n      \"MACCS\"        0.85           7        0.71429 \n\n","truncated":false}}
%---
%[output:5485d018]
%   data: {"dataType":"text","outputData":{"text":"[09:42:03][INFO]  --- C01 | Section 6: A substance not in the DB  [Stories L2] ---\n","truncated":false}}
%---
%[output:038a0818]
%   data: {"dataType":"text","outputData":{"text":"[09:42:04][INFO]  Check 5: the queried substance is not in the DB\n","truncated":false}}
%---
%[output:7b463377]
%   data: {"dataType":"text","outputData":{"text":"[09:42:04][INFO]  Top 3 for ECFP4:\n","truncated":false}}
%---
%[output:0a7c91de]
%   data: {"dataType":"text","outputData":{"text":"[09:42:04][INFO]    1. KETOPROFEN         T=0.42  is_drug=1\n[09:42:04][INFO]    2. ibuprofen          T=0.42  is_drug=0\n[09:42:04][INFO]    3. lactic acid        T=0.25  is_drug=0\n","truncated":false}}
%---
%[output:95d61325]
%   data: {"dataType":"text","outputData":{"text":"[09:42:05][INFO]  Top 3 for MACCS:\n","truncated":false}}
%---
%[output:83d3a548]
%   data: {"dataType":"text","outputData":{"text":"[09:42:05][INFO]    1. METHOXSALEN        T=0.65  is_drug=1\n[09:42:05][INFO]    2. vanillin           T=0.64  is_drug=0\n[09:42:05][INFO]    3. KETOPROFEN         T=0.61  is_drug=1\n","truncated":false}}
%---
%[output:77c05141]
%   data: {"dataType":"text","outputData":{"text":"[09:42:05][INFO]  --- C01 | Section 7: Summary  [Stories L2] ---\n","truncated":false}}
%---
%[output:0ec392ed]
%   data: {"dataType":"text","outputData":{"text":"[09:42:05][INFO]  1. Structural similarity narrows down candidates; it is not identification. Confirmation needs retention time, accurate mass and MS\/MS.\n","truncated":false}}
%---
%[output:66400f3f]
%   data: {"dataType":"text","outputData":{"text":"[09:42:05][INFO]  2. If the query is in the DB, T=1.0 is a matter of course. Performance shows only with the leave-one-out check.\n","truncated":false}}
%---
%[output:58b4e9f6]
%   data: {"dataType":"text","outputData":{"text":"[09:42:05][INFO]  3. The threshold for 'highly similar' depends on the fingerprint. Do not use one value for ECFP4 and MACCS.\n","truncated":false}}
%---
%[output:842a2a78]
%   data: {"dataType":"text","outputData":{"text":"[09:42:05][INFO]  4. Duplicated structures and contradicting labels (drug or not) can be found by checking canonical SMILES.\n","truncated":false}}
%---
