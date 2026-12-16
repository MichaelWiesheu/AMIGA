function [nodes, triangles, lines] = readFEMM_ans(file)

    [nodes, triangles, points, segments, arcsegments] = parseFEMM_ans(file);

    linesSegments = processFEMM_segments(nodes, segments, points);
    linesArcsegments = processFEMM_arcsegments(nodes, arcsegments, points);

    % shift arcsegments IDs by existing segments
    if ~isempty(linesSegments) && ~isempty(linesArcsegments)
        linesArcsegments(:, 3) = linesArcsegments(:, 3) + max(linesSegments(:, 3));
    end

    lines = [linesSegments; linesArcsegments];
end