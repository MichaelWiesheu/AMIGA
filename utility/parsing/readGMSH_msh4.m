function [nodes, triangles, lines] = readGMSH_msh4(filename)
    nodes = [];
    triangles = [];
    lines = [];

    fid = fopen(filename, 'r');
    if fid == -1
        error('Could not open file: %s', filename);
    end

    entityPhysical = containers.Map('KeyType', 'char', 'ValueType', 'int32');
    
    % -------------------------------------------------------------
    % First iteration: Entities and Nodes
    % -------------------------------------------------------------
    while ~feof(fid)

        line = strtrim(fgetl(fid));

        % -------------------------------------------------------------
        % Entities
        % -------------------------------------------------------------
        if strcmp(line, '$MeshFormat')
            line = strtrim(fgetl(fid));
            parts = sscanf(line, '%f %d %d');
            version = parts(1);
            if version < 4
                error('Only GMSH version 4 meshes supported!');
            end
        elseif strcmp(line, '$Entities')
            counts = sscanf(strtrim(fgetl(fid)), '%d');
            nPoints = counts(1);
            nCurves = counts(2);
            nSurfaces = counts(3);
            nVolumes = counts(4);

            % Points
            for iVol = 1:nPoints
                data = sscanf(strtrim(fgetl(fid)), '%f');
                entityTag = data(1);
                nPhysical = data(5);
                if nPhysical > 0
                    entityPhysical(sprintf('0_%d', entityTag)) = int32(data(6));
                end
            end
            % Curves
            for iCurve = 1:nCurves
                data = sscanf(strtrim(fgetl(fid)), '%f');
                entityTag = data(1);
                nPhysical = data(8);
                if nPhysical > 0
                    entityPhysical(sprintf('1_%d', entityTag)) = int32(data(9));
                end
            end
            % Surfaces
            for iSurf = 1:nSurfaces
                data = sscanf(strtrim(fgetl(fid)), '%f');
                entityTag = data(1);
                nPhysical = data(8);
                if nPhysical > 0
                    entityPhysical(sprintf('2_%d', entityTag)) = int32(data(9));
                end
            end
            % Volumes
            for iVol = 1:nVolumes
                data = sscanf(strtrim(fgetl(fid)), '%f');

                entityTag = data(1);
                nPhysical = data(8);
                if nPhysical > 0
                    entityPhysical(sprintf('3_%d', entityTag)) = int32(data(9));
                end
            end
            entityEnd = strtrim(fgetl(fid));
            assert(strcmp(entityEnd, '$EndEntities'));

        % -------------------------------------------------------------
        % Nodes
        % -------------------------------------------------------------
        elseif strcmp(line, '$Nodes')
            header = sscanf(strtrim(fgetl(fid)), '%d');
            nBlocks = header(1);
            nNodes = header(2);
            nodes = zeros(nNodes, 2);

            for iBlock = 1:nBlocks
                blockHeader = sscanf(strtrim(fgetl(fid)), '%d');
                % entityDim   = blockHeader(1);
                % entityTag   = blockHeader(2);
                % parametric  = blockHeader(3);
                nBlockNodes = blockHeader(4);
                % Node tags
                nodeTags = zeros(nBlockNodes, 1);
                for iNodes = 1:nBlockNodes
                    nodeTags(iNodes) = sscanf(strtrim(fgetl(fid)), '%d');
                end
                % Coordinates
                for iCoord = 1:nBlockNodes
                    data = sscanf(strtrim(fgetl(fid)), '%f');
                    nodes(nodeTags(iCoord), :) = data(1:2).';
                end
            end

            nodesEnd = strtrim(fgetl(fid));
            assert(strcmp(nodesEnd, '$EndNodes'));

        end
    end

    % -------------------------------------------------------------
    % Second iteration: collect Triangles and Lines
    % -------------------------------------------------------------
    fseek(fid, 0, 'bof');
    indLine = 0;
    indTriangle = 0;
    triangleData = {};
    lineData = {};
    
    while ~feof(fid)

        line = strtrim(fgetl(fid));

        % -------------------------------------------------------------
        % Triangles
        % -------------------------------------------------------------
        
        if strcmp(line, '$Elements')

            header = sscanf(strtrim(fgetl(fid)), '%d');
            nBlocks = header(1);

            for iBlock = 1:nBlocks

                blockHeader = sscanf(strtrim(fgetl(fid)), '%d');
                entityDim = blockHeader(1);
                entityTag = blockHeader(2);
                elementType = blockHeader(3);
                nBlockElements = blockHeader(4);

                % Get physical region for this entity
                key = sprintf('%d_%d', entityDim, entityTag);

                if isKey(entityPhysical, key)
                    regionID = entityPhysical(key);
                else
                    % No physical group associated with this entity
                    regionID = 0;
                end

                for iElements = 1:nBlockElements

                    data = sscanf(strtrim(fgetl(fid)), '%d');

                    switch elementType
                        case {1, 8}
                            nodeIDs = data(2:end);
                            indLine = indLine + 1;
                            lineData{indLine, 1} = [nodeIDs(:).', double(regionID)]; %#ok<AGROW>
                        case {2, 9}
                            nodeIDs = data(2:end);
                            indTriangle = indTriangle + 1;
                            triangleData{indTriangle, 1} = [nodeIDs(:).', double(regionID)]; %#ok<AGROW>
                        otherwise
                            warning('Element type %i not supported', elementType);
                    end
                end
            end

            elementsEnd = strtrim(fgetl(fid));
            assert(strcmp(elementsEnd, '$EndElements'));

            if indTriangle > 0
                triangles = vertcat(triangleData{:});
            end
            if indLine > 0
                lines = vertcat(lineData{:});
            end

            break;
        end
    end
end