function testScripts(testDir)

    % 1. Find all .m files recursively
    files = dir(fullfile(testDir, '**', '*.m'));
    fileList = fullfile({files.folder}, {files.name});
    
    % 2. Store file list in a temporary file
    tempFile = [tempname, '.mat'];
    save(tempFile, 'fileList');
    
    % Ensure temporary file is deleted on exit
    cleanupObj = onCleanup(@() delete(tempFile));
    
    nFiles = numel(fileList);
    
    fprintf('Found %d MATLAB files.\n', nFiles);
    
    % 3. Execute all files sequentially
    for i = 1:nFiles
        data = load(tempFile, 'fileList');
        currentFile = data.fileList{i};
    
        fprintf('[%d/%d] Testing: %s\n', i, nFiles, currentFile);
    
        try
            executeScript(currentFile);
        catch ME
            fprintf(2, '\nTEST FAILED\n');
            fprintf(2, 'File: %s\n', currentFile);
            fprintf(2, 'Error: %s\n', ME.message);
    
            rethrow(ME);
        end
    end
    
    fprintf('\nAll %d files passed successfully.\n', nFiles);
end

function executeScript(scriptPath)
    % Separate workspace protects the test runner
    run(scriptPath);
end
