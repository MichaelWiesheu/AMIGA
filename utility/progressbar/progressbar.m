% Simple progressbar
% adjusted from https://github.com/ayyu/sholl-analysis-matlab/blob/master/textprogressbar.m

function progressbar(value)

    persistent progressbarStatus;   % 0: not started |  1: ongoing  | 2: finalized
    persistent progressbarStartTime;
    persistent previousValue;

    numberDotsMax = 10;
    numberPercentageLength = 10;
    numberTimeLength = 35;

    if nargin==0
        value = '';
    end

    if isempty(progressbarStatus)
        progressbarStatus = 0;
    end
    if isempty(previousValue)
        previousValue = -1;
    end

    if isstring(value)
        value = char(value);
    end
    % Update printChar according to input
    if ischar(value)
        printChar = value;
        if progressbarStatus == 0
            progressbarStartTime = tic();
            printChar = [printChar repmat(' ', 1, numberDotsMax+numberPercentageLength+numberTimeLength) 9];
        elseif progressbarStatus == 1
            progressbarStatus = 2;
            % printChar = [9 printChar ' in ' num2str(toc(progressbarStartTime)) ' seconds \n'];
            printChar = ' finished \n';
        end
    elseif isnumeric(value)
        percentageValue = floor(value*100);
        if previousValue == percentageValue
            % Only update progressbar if there is a change in progress
            return
        else
            previousValue = percentageValue;
        end
        percentageChar = [num2str(percentageValue) '%%'];
        percentageChar = [percentageChar repmat(' ', 1, numberPercentageLength-length(percentageChar)-1)];
        nDots = floor(value*numberDotsMax);
        dotOut = ['[' repmat('.', 1, nDots) repmat(' ', 1, numberDotsMax-nDots) ']'];
        % time estimation
        currentTime = toc(progressbarStartTime);
        currentHours = floor(currentTime/3600);
        currentMins = floor(mod(currentTime, 3600)/60);
        currentSecs = mod(currentTime, 60);
        estimatedTime = currentTime/max(value, 1e-2);
        estHours = floor(estimatedTime/3600);
        estMins = floor(mod(estimatedTime, 3600)/60);
        estSecs = mod(estimatedTime, 60);        
        timeChar = sprintf('\t %02d:%02d:%06.3f / %02d:%02d:%06.3f \t', currentHours, currentMins, currentSecs, estHours, estMins, estSecs);

        printChar = [percentageChar dotOut timeChar];
        restoreChar = repmat('\b', 1, length(printChar)-1);
    else
        error('Input must be either a char or a numeric value');
    end

    if progressbarStatus == 0
        fprintf(printChar);
        progressbarStatus = 1;
    elseif progressbarStatus == 1
        fprintf(restoreChar);
        fprintf(printChar);
    elseif  progressbarStatus == 2
        fprintf(printChar);
        progressbarStatus = 0;
    end
end