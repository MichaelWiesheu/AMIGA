function [nodes, triangles, lines] = readGMSH_m(filename)
    run(filename)
    nodes = msh.POS;

    if isfield(msh, "TRIANGLES")
        triangles = msh.TRIANGLES;
        lines = msh.LINES;
    elseif isfield(msh, "TRIANGLES6")
        triangles = msh.TRIANGLES6;
        lines = msh.LINES3;
    else
        error('readGmsh_m:InvalidOrder', 'Could not find a valid mesh of order %s', '1 2');
    end
end