classdef TestFormatReadyMessage < matlab.unittest.TestCase
% TestFormatReadyMessage  Unit tests for emk.setup.formatReadyMessage (ADR-010).
%
% formatReadyMessage(info) turns facts about a finished setup into plain
% sentences for the user.  It is a pure function: no Python, no logging.
%
% Run with:
%   addpath(genpath("src"));
%   results = run(TestFormatReadyMessage);

    methods (TestMethodSetup)
        function setupPath(tc) %#ok<MANU>
            addpath(genpath("src"));
        end
    end

    methods (Static, Access = private)
        function info = onlineTemp()
            info = struct("rdkitVersion", "2026.9.3", "pythonVersion", "3.14", ...
                "platform", "online", "installDir", "/home/matlab/emk_site", ...
                "persistent", false);
        end

        function s = joined(lines)
            s = strjoin(lines, newline);
        end
    end

    methods (Test)
        function test_returnsNonEmptyStringRow(tc)
            lines = emk.setup.formatReadyMessage(tc.onlineTemp());
            tc.verifyClass(lines, "string");
            tc.verifyTrue(isrow(lines));
            tc.verifyGreaterThanOrEqual(numel(lines), 1);
            tc.verifyTrue(all(strlength(lines) > 0));
        end

        function test_firstLine_statesVersionsAndReady(tc)
            lines = emk.setup.formatReadyMessage(tc.onlineTemp());
            tc.verifySubstring(lines(1), "RDKit 2026.9.3");
            tc.verifySubstring(lines(1), "Python 3.14");
            tc.verifySubstring(lower(lines(1)), "ready");
        end

        function test_onlineTemporary_explainsSessionEndAndRerun(tc)
            s = lower(tc.joined(emk.setup.formatReadyMessage(tc.onlineTemp())));
            tc.verifySubstring(s, "session");
            tc.verifySubstring(s, "deleted");
            tc.verifySubstring(s, "emk.setup.ensure");
        end

        function test_onlinePersistent_explainsDriveResync(tc)
            info = tc.onlineTemp();
            info.persistent = true;
            info.installDir = "/MATLAB Drive/emk_site";
            s = lower(tc.joined(emk.setup.formatReadyMessage(info)));
            tc.verifySubstring(s, "matlab drive");
            tc.verifySubstring(s, "resync");
            tc.verifyFalse(contains(s, "deleted"));
        end

        function test_desktop_hasNoSessionWarning(tc)
            info = tc.onlineTemp();
            info.platform = "windows";
            info.installDir = "python_env";
            s = lower(tc.joined(emk.setup.formatReadyMessage(info)));
            tc.verifySubstring(s, "rdkit 2026.9.3");
            tc.verifyFalse(contains(s, "deleted"));
            tc.verifyFalse(contains(s, "session"));
        end

        function test_noInternalJargon(tc)
            for isPersist = [false true]
                info = tc.onlineTemp();
                info.persistent = isPersist;
                s = tc.joined(emk.setup.formatReadyMessage(info));
                tc.verifyFalse(contains(s, "persistent="));
                tc.verifyFalse(contains(s, "target dir"));
            end
        end

        function test_allAscii(tc)
            for platform = ["online" "windows"]
                info = tc.onlineTemp();
                info.platform = platform;
                s = char(tc.joined(emk.setup.formatReadyMessage(info)));
                tc.verifyTrue(all(s < 128));
            end
        end

        function test_onlineWithoutInstallDir_stillReturnsReadyLine(tc)
            info = tc.onlineTemp();
            info.installDir = "";
            lines = emk.setup.formatReadyMessage(info);
            tc.verifySubstring(lines(1), "RDKit 2026.9.3");
        end

        function test_missingField_isInvalidInfo(tc)
            info = rmfield(tc.onlineTemp(), "rdkitVersion");
            tc.verifyError(@() emk.setup.formatReadyMessage(info), ...
                "emk:setup:formatReadyMessage:invalidInfo");
        end

        function test_nonStruct_isInvalidInfo(tc)
            tc.verifyError(@() emk.setup.formatReadyMessage("ready"), ...
                "emk:setup:formatReadyMessage:invalidInfo");
        end
    end
end
