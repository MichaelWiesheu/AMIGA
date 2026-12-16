function mustHaveExtension(path, extensions)
    arguments
        path (1, 1) string
        extensions (1, :) string
    end

    [~, ~, ext] = fileparts(path);

    if ~any(strcmpi(ext, extensions))
        error('mustHaveExtension:InvalidExtension', 'File extension must be one of: %s.', strjoin(extensions, ', '));
    end
end
