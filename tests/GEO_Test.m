function [srf, patches, parameters] = GEO_Test(parameters)
    draw_geometry = true;
    % Standard parameters
    a = 1;
    b = 1;
    r = 3;
    phi = pi/4;
    
    if nargin == 1
        param_names = fieldnames (parameters);
        for iParam  = 1:numel (param_names)
          eval ([param_names{iParam} '= parameters.(param_names{iParam});']);
        end
    end

    srf(1) = nrb4surf([0,0], [a^2, 0], [0, b], [a^2, b]);
    xcirc = a^2 - b/tan(phi);
    srf(2) = nrbruled(nrbline([a^2, 0], [a^2, b]), nrbcirc(r, [xcirc, 0], 0, phi));

    p0 = nrbeval(nrbextract(srf(2), 2), 0);
    p1 = nrbeval(nrbextract(srf(2), 2), 1);

    srf(3) = nrbruled(nrbline([0, b], [0, p1(2)]), nrbline(p0, p1));


    for i = 1:numel(srf)
        srf(i) = nrbdegelev(srf(i), [3,3] - srf(i).order);
    end

    patches.Iron = 1;
    patches.Magnets = 2;
    patches.Air = 3;
    

    if (draw_geometry)
        figure()
        clf
        hold on
        
        nrbplotcol(srf(1), [10,10], 'color', [0.3,0.3,0.3]);
        nrbplotcol(srf(2), [10,10], 'color', 'green');
        nrbplotcol(srf(3), [10,10], 'color', [0.1,0.1,1]);

        view(2)
        axis equal
        drawnow();
    end
end
