function x = load_var(file, name)
%LOAD_VAR Load one variable from a MAT-file.
%   x = smd.load_var(file) returns the first variable (legacy files hold one),
%   replacing the legacy load/whos/eval idiom. x = smd.load_var(file, name)
%   returns the named variable.
if nargin < 2
    info = whos('-file', file);
    name = info(1).name;
end
S = load(file, name);
x = S.(name);
end
