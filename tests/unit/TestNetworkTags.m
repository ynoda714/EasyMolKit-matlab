classdef TestNetworkTags < matlab.unittest.TestCase
% TestNetworkTags  Guard for ADR-011: network-dependent tests carry the
%   "Network" tag so the default unit run can exclude them.
%
%   Default run (no network):
%     s = testsuite("tests/unit");
%     s = s.selectIf(~matlab.unittest.selectors.HasTag("Network"));
%   Network run (explicit):
%     s = testsuite("tests/unit", Tag="Network");
%
%   Tests (RDKit NOT required):
%     TC1: each network-dependent class has at least N tagged tests
%     TC2: each network-dependent class keeps at least M untagged
%          (offline) tests in the default run (tags are per method)
%     TC3: representative offline / network tests are classified correctly
%     TC4: the default selection excludes every tagged test
%     TC5: only the tag "Network" is used in these classes
%
%   The bounds are lower bounds so adding tests never breaks this guard.
%   Re-measure when a bound must move; do not lower it to silence a failure.

    properties (TestParameter)
        cls = struct( ...
            "TestDataset",      struct(name="TestDataset",      minNet=32, minOffline=10), ...
            "TestDb",           struct(name="TestDb",           minNet=61, minOffline=34), ...
            "TestPubchemFetch", struct(name="TestPubchemFetch", minNet=34, minOffline=7));
    end

    methods (Test)

        function test_networkTag_hasEnoughTaggedTests(tc, cls)
            s = TestNetworkTags.classSuite_(cls.name);
            nNet = numel(s.selectIf(matlab.unittest.selectors.HasTag("Network")));
            tc.verifyGreaterThanOrEqual(nNet, cls.minNet, ...
                cls.name + ": network-dependent tests must carry TestTags 'Network'");
        end

        function test_networkTag_keepsOfflineTestsUntagged(tc, cls)
            s = TestNetworkTags.classSuite_(cls.name);
            nOff = numel(s.selectIf(~matlab.unittest.selectors.HasTag("Network")));
            tc.verifyGreaterThanOrEqual(nOff, cls.minOffline, ...
                cls.name + ": offline tests must stay in the default run (tag per method, not per class)");
        end

        function test_networkTag_representativeClassification(tc)
            has = @(n) TestNetworkTags.isTagged_(n);
            tc.verifyFalse(has("TestDataset/test_esol_unknownOption_throwsInvalidInput"), ...
                "argument validation needs no network");
            tc.verifyTrue(has("TestDataset/test_esol_returnsTable"), ...
                "esol download needs network");
            tc.verifyTrue(has("TestDataset/test_chemblOralDrugs_returnsTable"), ...
                "ChEMBL fetch needs network");
            tc.verifyTrue(has("TestDb/test_searchChembl_typeNameIsAccepted"), ...
                "valid input reaches the network even though failures are tolerated");
            tc.verifyTrue(has("TestDb/test_searchPubchem_charInput_doesNotThrowInvalidInput"), ...
                "valid char input reaches the network");
            tc.verifyTrue(has("TestPubchemFetch/test_charInput_acceptedBeforePython"), ...
                "valid char input reaches the network (same shape as the TestDb case)");
            tc.verifyTrue(has("TestPubchemFetch/test_validNamespaces_noInvalidNamespaceError(validNamespace=name)"), ...
                "a valid NameSpace passes validation and continues into the Python path");
            tc.verifyFalse(has("TestPubchemFetch/test_emptyString_throwsInvalidInput"), ...
                "rejected input never reaches the network");
        end

        function test_networkTag_defaultSelectionExcludesTagged(tc)
            s = testsuite(fullfile("tests", "unit", "TestDataset.m"));
            d = s.selectIf(~matlab.unittest.selectors.HasTag("Network"));
            tags = arrayfun(@(t) any(string(t.Tags) == "Network"), d);
            tc.verifyFalse(any(tags), "default selection must contain no Network-tagged test");
            tc.verifyLessThan(numel(d), numel(s), ...
                "default selection must drop at least one TestDataset test");
        end

        function test_networkTag_onlyNetworkTagUsed(tc, cls)
            s = TestNetworkTags.classSuite_(cls.name);
            tags = unique(string([s.Tags]));
            tc.verifyEmpty(setdiff(tags, "Network"), ...
                cls.name + ": unexpected tag names (ADR-011 allows only 'Network')");
        end

    end

    methods (Static, Access = private)

        function s = classSuite_(name)
            s = testsuite(fullfile("tests", "unit", name + ".m"));
        end

        function tf = isTagged_(testName)
            cn = extractBefore(testName, "/");
            s = TestNetworkTags.classSuite_(cn);
            k = find(string({s.Name}) == testName, 1);
            assert(~isempty(k), "TestNetworkTags:notFound", "Test not found: %s", testName);
            tf = any(string(s(k).Tags) == "Network");
        end

    end
end
