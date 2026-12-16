function [nodes, triangles, points, lines, arcs] = readFEMM_ans(file)

    nodes = [];
    triangles = [];
    points = [];
    lines = [];
    arcs = [];

    fid = fopen(file, 'r');

    if fid == -1
        error('Could not open FEMM file: %s', file);
    end

    while ~feof(fid)

        line = strtrim(fgetl(fid));

        % ---------------------------------------------------------
        % Geometry points
        % ---------------------------------------------------------
        if startsWith(line, '[NumPoints]')

            nPoints = sscanf(line, '[NumPoints] = %d');
            points = zeros(nPoints, 2);

            for iPoint = 1:nPoints
                data = sscanf(fgetl(fid), '%f');
                points(iPoint, :) = data(1:2).';
            end

        % ---------------------------------------------------------
        % Geometry lines
        % ---------------------------------------------------------
        elseif startsWith(line, '[NumSegments]')

            nLines = sscanf(line, '[NumSegments] = %d');
            lines = zeros(nLines, 3);

            for iLine = 1:nLines
                data = sscanf(fgetl(fid), '%f');

                % Start point, end point, boundary ID
                lines(iLine, :) = [data(1:2).' + 1, data(4)];
            end

        % ---------------------------------------------------------
        % Geometry arcs
        % ---------------------------------------------------------
        elseif startsWith(line, '[NumArcSegments]')

            nArcs = sscanf(line, '[NumArcSegments] = %d');
            arcs = zeros(nArcs, 4);

            for iArc = 1:nArcs
                data = sscanf(fgetl(fid), '%f');

                % Start point, end point, angle, boundary ID
                arcs(iArc, :) = [data(1:2).' + 1, data(3), data(5)];
            end

        % ---------------------------------------------------------
        % Solution: mesh nodes and triangles
        % ---------------------------------------------------------
        elseif strcmp(line, '[Solution]')

            % -----------------------------------------------------
            % Mesh nodes
            % -----------------------------------------------------
            nNodes = sscanf(fgetl(fid), '%d');
            nodes = zeros(nNodes, 2);

            for iNode = 1:nNodes
                data = sscanf(fgetl(fid), '%f');
                nodes(iNode, :) = data(1:2).';
            end

            % -----------------------------------------------------
            % Mesh triangles
            % -----------------------------------------------------
            nTriangles = sscanf(fgetl(fid), '%d');
            triangles = zeros(nTriangles, 4);

            for iTriangle = 1:nTriangles
                data = sscanf(fgetl(fid), '%d');

                % Three node IDs and region ID
                triangles(iTriangle, :) = data(1:4).' + 1;
            end

            break;
        end
    end
end