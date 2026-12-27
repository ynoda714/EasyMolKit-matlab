function [text, changed] = enableImportSiteText(raw)
% enableImportSiteText Enable site initialization without changing line endings.
    text = string(raw);
    changed = false;
    if ~isempty(regexp(char(text), '(?m)^[ \t]*import site[ \t]*\r?$', 'once'))
        return
    end
    if isempty(regexp(char(text), '(?m)^[ \t]*#[ \t]*import site[ \t]*\r?$', 'once'))
        error("emk:setup:enableImportSiteText:noImportSite", "No import site line found.");
    end
    text = string(regexprep(char(text), '(?m)^([ \t]*)#[ \t]*(import site[ \t]*\r?)$', '$1$2'));
    changed = true;
end
