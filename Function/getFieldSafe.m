function val = getFieldSafe(structure, fieldName, default)
    if isfield(structure, fieldName)
        val = structure.(fieldName);
    else
        val = default;
    end
end
