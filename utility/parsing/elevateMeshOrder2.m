function [nodes, triangles, lines] = elevateMeshOrder2(nodes, triangles, lines)
    
    assert(size(triangles, 2) == 4, 'Not a valid first order triangle mesh');
    assert(size(lines, 2) == 3, 'Not a valid first order triangle mesh');

    nv = size(nodes, 1);
    nt = size(triangles, 1);
    edges = sort([triangles(:, [1,2]); triangles(:, [2,3]); triangles(:, [1,3])], 2);
    [uniqueEdges, ~, ic] = unique(edges, 'rows');
    centerPoints = (nodes(uniqueEdges(:,1), :) + nodes(uniqueEdges(:,2), :))/2;
    m12 = nv + ic(1:nt);
    m23 = nv + ic(nt+1:2*nt);
    m31 = nv + ic(2*nt+1:3*nt);
    nodes = [nodes; centerPoints];
    triangles = [triangles(:,1:3), m12, m23, m31, triangles(:, 4)];

    lineEdges = sort(lines(:, 1:2), 2);

    [found, idx] = ismember(lineEdges, uniqueEdges, 'rows');

    assert(all(found), 'Some boundary lines are not mesh edges!');

    lines = [lines(:, 1:2), nv + idx, lines(:,3)];

end