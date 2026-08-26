% replaceInFile("point{11,", "point{41,", "GEO_SyRMrotor_2_new.m");
% replaceInFile("point{12,", "point{42,", "GEO_SyRMrotor_2_new.m");
% replaceInFile("point{13,", "point{11,", "GEO_SyRMrotor_2_new.m");
% replaceInFile("point{14,", "point{12,", "GEO_SyRMrotor_2_new.m");
% replaceInFile("point{15,", "point{10,", "GEO_SyRMrotor_2_new.m");
% 
% replaceInFile("point{31,", "point{51,", "GEO_SyRMrotor_2_new.m");
% replaceInFile("point{32,", "point{52,", "GEO_SyRMrotor_2_new.m");
% replaceInFile("point{33,", "point{31,", "GEO_SyRMrotor_2_new.m");
% replaceInFile("point{34,", "point{32,", "GEO_SyRMrotor_2_new.m");
% replaceInFile("point{35,", "point{30,", "GEO_SyRMrotor_2_new.m");

replaceInFile("point{10,", "point{9,", "GEO_SyRMrotor_2_new.m");
replaceInFile("point{11,", "point{10,", "GEO_SyRMrotor_2_new.m");
replaceInFile("point{12,", "point{11,", "GEO_SyRMrotor_2_new.m");
replaceInFile("point{30,", "point{29,", "GEO_SyRMrotor_2_new.m");
replaceInFile("point{31,", "point{30,", "GEO_SyRMrotor_2_new.m");
replaceInFile("point{32,", "point{31,", "GEO_SyRMrotor_2_new.m");



function replaceInFile(string1, string2, filename)
    % REPLACEINFILE Replaces all occurrences of string1 with string2 in a file.
    % 
    % Usage: replaceInFile('oldText', 'newText', 'myFile.txt')
    
    % Read the full text from the file
    fileContent = fileread(filename);
    
    % Replace all occurrences of string1 with string2
    updatedContent = strrep(fileContent, string1, string2);
    
    % Open the file with write permissions ('w' overwrites the original file)
    fid = fopen(filename, 'w');
    if fid == -1
        error('Could not open file "%s" for writing.', filename);
    end
    
    % Write the modified content back and close
    fwrite(fid, updatedContent);
    fclose(fid);
end