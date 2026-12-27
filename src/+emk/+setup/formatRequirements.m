function text = formatRequirements(items)
% formatRequirements Format pinned wheel requirements with SHA-256 hashes.
    rows = items(items.group ~= "python" & items.group ~= "pip", :);
    if height(rows) == 0
        error("emk:setup:formatRequirements:invalidItems", "No wheel requirements supplied.");
    end
    lines = rows.name + "==" + rows.version + " --hash=sha256:" + rows.sha256;
    text = strjoin(lines, newline) + newline;
end
