classdef IGA_RegionThermal < IGA_Region

    properties
        Temperature;
        FigureTRes, FigureTResBoundaries, FigureTResInterfaces, FigureTemperature;
    end

    methods

        function obj = IGA_RegionThermal()
            obj@IGA_Region();
        end

        function generateSpaces(obj)
            progressbar([obj.Name ': Generating function spaces: '])

            % pre-evaluated spaces
            obj.SpacesEval  = cell (1, obj.NumberPatches);

            % temporary cell arrays
            spaces  = cell (1, obj.NumberPatches);
            for iPatch = 1:obj.NumberPatches
                [knots, ~] = kntrefine (obj.Geometry(iPatch).nurbs.knots, obj.SubdivisionsPatches-1, obj.FormFunctionDegree, obj.FormFunctionDegree - 1);
                spaces{iPatch}  = sp_bspline (knots, obj.FormFunctionDegree, obj.Meshes.msh_patch{iPatch});
                obj.SpacesEval{iPatch}  = sp_precompute(spaces{iPatch}, obj.MeshesEval{iPatch}, 'value', true, 'gradient', true);
                progressbar(iPatch/obj.NumberPatches);
            end
            obj.Spaces  = sp_multipatch(spaces, obj.Meshes, obj.Interfaces, obj.BoundaryInterfaces);

            % init values
            obj.NumberDOF = obj.Spaces.ndof;
            obj.Temperature = zeros(obj.NumberDOF, 1);

            progressbar('finished');
        end

        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOF, obj.NumberDOF);
            if nargout == 2
                Mlin = sparse(obj.NumberDOF, obj.NumberDOF);
                for iMat = 1:numel(obj.Materials)
                    rho = obj.Materials(iMat).Material.getRho();
                    cp = obj.Materials(iMat).Material.getCp();
                    Mlin = Mlin + op_u_v_mp_eval(obj.Spaces, obj.SpacesEval, obj.Spaces, obj.SpacesEval, obj.Meshes, obj.MeshesEval, rho*cp, obj.Materials(iMat).Patches);
                end
            end
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOF, obj.NumberDOF);
            if nargout == 2
                Klin = sparse(obj.NumberDOF, obj.NumberDOF);
                for iMat = 1:numel(obj.Materials)
                    kap = obj.Materials(iMat).Material.getKappa();
                    Klin = Klin - op_gradu_gradv_mp_eval(obj.Spaces, obj.SpacesEval, obj.Spaces, obj.SpacesEval, obj.Meshes, obj.MeshesEval, kap, obj.Materials(iMat).Patches);
                end
            end
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.NumberDOF, 1);
            for iEXC = 1:numel(obj.Excitations)
                if ~obj.Excitations(iEXC).Excitation.IsConstant
                    Fnonlin = Fnonlin + obj.Excitations(iEXC).Excitation.getEXCvalues(t);
                end
            end
            if nargout == 2
                Flin = sparse(obj.NumberDOF, 1);
                for iEXC = 1:numel(obj.Excitations)
                    if obj.Excitations(iEXC).Excitation.IsConstant
                        Flin = Flin + obj.Excitations(iEXC).Excitation.getEXCvalues(t);
                    end
                end
            end
        end

        function J = JacobianMatrix(obj, t, y)
            % No nonlinear materials implemented
            J = sparse(obj.NumberDOF, obj.NumberDOF);
        end

        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            obj.Solution.Values = ys;
            if ~isempty(obj.EvaluationShapeValues)
                obj.EvaluationValues = reshape(sum(full(obj.EvaluationShapeValues{1}).*permute(ys, [3,1,2]), 2), [], numel(ts));
            end
        end

        function plotEvaluationValues(obj)
            offset = 273.15;
            plot(obj.Solution.Time, obj.EvaluationValues-offset);
        end

        function plotTemperature(obj, t, cols)
            if ~exist("t", "var")
                t = 0;
            end
            if size(obj.Solution.Values, 2) > 1
                obj.Temperature = interp1(obj.Solution.Time, obj.Solution.Values', t, "linear", "extrap")';
            else
                obj.Temperature = obj.Solution.Values;
            end
            offset = 273.15;
            if ~exist('cols', 'var')
                cols = [min(obj.Temperature), max(obj.Temperature)] - offset;
            end
            if cols(1) == cols(2) 
                cols(2) = cols(2)+1e-6;
            end
            if ~isfield(obj.Geometry, 'PlotValues')
                obj.calculatePlotValues();
            end

            if ~ishandle(obj.FigureTRes)
                obj.FigureTRes = figure('Name', 'Temperature Plot', 'NumberTitle', 'off', 'Position', [0 0 800 500]);
                hold on
                c = colorbar();
                c.TickLabelInterpreter = 'latex';
                c.Label.Interpreter = 'latex';
                c.Label.String = 'Temperature ($^\circ C$)';
                c.FontSize = 18;
                c.Label.FontSize = 20;
                view([0, 90]);
                axis equal;
            else
                % figure(obj.FigureTRes); % focus existing figure
            end

            % if figure already exists, update current one
            for iPatch = 1:obj.NumberPatches
                t_loc = obj.Temperature(obj.Spaces.gnum{iPatch});
                Temp = sum(obj.Geometry(iPatch).PlotValues{1}.* reshape(t_loc, 1, 1, []), 3) - offset;
                if ishandle(obj.FigureTemperature(iPatch))
                    set(obj.FigureTemperature(iPatch), 'XData', obj.Geometry(iPatch).PlotPoints{1}, 'YData', obj.Geometry(iPatch).PlotPoints{2}, 'ZData', Temp, 'LevelList', linspace(cols(1), cols(2), 20));
                    % set(obj.FigureTemperature(iPatch), 'XData', obj.Geometry(iPatch).PlotPoints{1}, 'YData', obj.Geometry(iPatch).PlotPoints{2}, 'CData', Temp);
                else
                    % [obj.FigureTemperature(iPatch)] = surf(obj.Geometry(iPatch).PlotPoints{1}, obj.Geometry(iPatch).PlotPoints{2}, Temp, 'EdgeColor','none');
                    % [obj.FigureTemperature(iPatch)] = pcolor(obj.Geometry(iPatch).PlotPoints{1}, obj.Geometry(iPatch).PlotPoints{2}, Temp, 'EdgeColor','none');
                    [~, obj.FigureTemperature(iPatch)] = contourf(obj.Geometry(iPatch).PlotPoints{1}, obj.Geometry(iPatch).PlotPoints{2}, Temp, linspace(cols(1), cols(2), 20));
                    set(obj.FigureTemperature(iPatch), 'LineColor', 'none');
                end
            end
            % interfaces
            % for iInt = 1:numel(obj.Interfaces)
            %     if ishandle(obj.FigureTResInterfaces(iInt))
            %         set(obj.FigureTResInterfaces(iInt), 'XData', obj.Interfaces(iInt).PlotPoints{1}, 'YData', obj.Interfaces(iInt).PlotPoints{2});
            %     else
            %         obj.FigureTResInterfaces(iInt) = plot(obj.Interfaces(iInt).PlotPoints{1}, obj.Interfaces(iInt).PlotPoints{2}, "Color", obj.Interfaces(iInt).PlotColor);
            %     end                           
            % end
            % boundaries
            for iBnd = 1:numel(obj.Boundaries)
                if ishandle(obj.FigureTResBoundaries(iBnd))
                    set(obj.FigureTResBoundaries(iBnd), 'XData', obj.Boundaries(iBnd).PlotPoints{1}, 'YData', obj.Boundaries(iBnd).PlotPoints{2});
                else
                    obj.FigureTResBoundaries(iBnd) = plot(obj.Boundaries(iBnd).PlotPoints{1}, obj.Boundaries(iBnd).PlotPoints{2}, "Color", obj.Boundaries(iBnd).PlotColor);
                end
            end
            drawnow();

            % xlim(obj.PlotLimitsX);
            % ylim(obj.PlotLimitsY);
            clim(cols);
            title(['Solution at time: ' num2str(t)]);
        end

        function exportTransientParaview(obj, name, timeSteps)
            progressbar(['Exporting to paraview: '])
            for iTime = 1:numel(timeSteps)
                x = deval(obj.TBD, timeSteps(iTime));
                %                 obj.Temperature = ... TBD!
                obj.exportSolutionParaView(['paraview/' name], iTime, timeSteps);
                progressbar(iTime/numel(timeSteps));
            end
            progressbar('finished');
        end

        function initializeFigures(obj)
            initializeFigures@IGA_Region(obj);
            obj.FigureTRes = gobjects(1);
            obj.FigureTResInterfaces = gobjects(numel(obj.Interfaces), 1);
            obj.FigureTResBoundaries = gobjects(numel(obj.Boundaries), 1);
            obj.FigureTemperature = gobjects(obj.NumberPatches, 1);

        end

        function exportSolutionParaView(obj, filename, timeIndex, timeSteps)
            disp("TBDDDDDD!")
            if nargin <= 1
                filename = 'paraview/TempMotor';
            end
            if ~exist('timeIndex', 'var')
                timeIndex = 1;
                timeSteps = 1;
            end

            str1 = cat (2,'<?xml version="1.0"?> \n', '<VTKFile type="Collection" version="0.1"> \n', '<Collection> \n');
            str2 = cat (2, '<DataSet timestep="%d" group="" part="%d" file="%s.vts"/> \n');
            str3 = cat (2, '</Collection>\n', '</VTKFile> \n');

            if (length (filename) < 4 || ~strcmp (filename(end-3:end), '.pvd'))
                pvd_filename = cat (2, filename, '.pvd');
            else
                pvd_filename = filename;
                filename = filename (1:end-4);
            end

            if timeIndex == 1
                fid = fopen (pvd_filename, 'w');
                fprintf (fid, str1);
            else
                fid = fopen (pvd_filename, 'a');
            end

            if (fid < 0)
                error ('exportSolutionParaView: could not open file %s', pvd_filename);
            end

            ind = union (find (filename == '/', 1, 'last'), find (filename == '\', 1, 'last')) + 1;
            if (isempty (ind)); ind = 1; end

            offset = 273.15;%0;%
            % Rotor
            for iPatch = 1:obj.NumberPatchesRotor
                filename_patch_without_path = cat (2, filename(ind:end), '_', num2str(timeIndex-1), '_', num2str (iPatch));
                filename_patch = cat (2, filename, '_', num2str(timeIndex-1), '_', num2str (iPatch));
                vts_pts = [];
                vts_pts(1,:,:) = obj.GeoPlotPointsRotor{iPatch}{1, 1};
                vts_pts(2,:,:) = obj.GeoPlotPointsRotor{iPatch}{2, 1};
                T_loc = obj.TemperatureRotor(obj.MultipatchSpaceRotor.gnum{iPatch}) - offset;
                T_pts = sum(obj.RotorShapeValues{iPatch}{1}(:, :, :).* reshape(T_loc, 1, 1, []), 3);
                msh_to_vtk (vts_pts, T_pts, filename_patch, 'T');
                fprintf (fid, str2, timeSteps(timeIndex), iPatch, filename_patch_without_path);
            end
            % Stator
            for iPatch = 1:obj.NumberPatchesStator
                filename_patch_without_path = cat (2, filename(ind:end), '_', num2str(timeIndex-1), '_', num2str (iPatch+obj.NumberPatchesRotor));
                filename_patch = cat (2, filename, '_', num2str(timeIndex-1), '_', num2str (iPatch+obj.NumberPatchesRotor));
                vts_pts = [];
                vts_pts(1,:,:) = obj.GeoPlotPointsStator{iPatch}{1, 1};
                vts_pts(2,:,:) = obj.GeoPlotPointsStator{iPatch}{2, 1};
                T_loc = obj.TemperatureStator(obj.MultipatchSpaceStator.gnum{iPatch}) - offset;
                T_pts = sum(obj.StatorShapeValues{iPatch}{1}(:, :, :).* reshape(T_loc, 1, 1, []), 3);
                msh_to_vtk (vts_pts, T_pts, filename_patch, 'T');
                fprintf (fid, str2, timeSteps(timeIndex), iPatch+obj.NumberPatchesRotor, filename_patch_without_path);
            end
            if timeIndex == numel(timeSteps)
                fprintf (fid, str3);
            end
            fclose (fid);
        end
    end
end