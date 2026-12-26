function name=atom_workspace_name(request)
% Reserve an unused name without executing user-supplied expressions.
name=char(request);
assert(isrow(name) && isvarname(name),'请使用合法的 MATLAB 变量名。')
name=matlab.lang.makeUniqueStrings(name,evalin('base','who'),namelengthmax);
end
