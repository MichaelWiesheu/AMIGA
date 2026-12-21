% find the triangle ids and side numbers for the specified boundary nodes
function [triangleNumbers, sideNumbers] = getFEMboundarySides(triangles, boundaries)
    arguments
        triangles (:,3) double;
        boundaries (:,2) double;
    end
    edge1sort = sort(triangles(:, [1,2]), 2);
    edge2sort = sort(triangles(:, [2,3]), 2);
    edge3sort = sort(triangles(:, [3,1]), 2);
    boundarySort = sort(boundaries, 2);

    t1 = ismember(edge1sort, boundarySort, 'rows');
    t2 = ismember(edge2sort, boundarySort, 'rows');
    t3 = ismember(edge3sort, boundarySort, 'rows');

    t1ind = find(t1);
    t2ind = find(t2);
    t3ind = find(t3);
    
    triangleNumbers = [t1ind; t2ind; t3ind];
    sideNumbers = [ones(numel(t1ind), 1); 2*ones(numel(t2ind), 1); 3*ones(numel(t3ind), 1)];

    assert(size(triangleNumbers, 1) == size(boundaries, 1), "Either a boundary was not found or it is an ambiguous iterface!");
end