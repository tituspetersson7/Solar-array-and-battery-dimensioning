function S = fill_defaults(S, d)
%FILL_DEFAULTS  Add every field of the defaults d that the settings S lack.
%   S = fill_defaults(S, d)
%   Fields already in S are kept, whatever their value (even empty).
fn = fieldnames(d);
for j = 1:numel(fn)
    if ~isfield(S, fn{j}), S.(fn{j}) = d.(fn{j}); end
end
end
