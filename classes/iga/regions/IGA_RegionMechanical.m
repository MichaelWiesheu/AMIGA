classdef IGA_RegionMechanical < IGA_Region

    properties
        Displacement;
        FigureDeformation;
        GeometryDeform, BoundariesDeform, InterfacesDeform, BoundaryInterfacesDeform
    end

    methods

        function obj = IGA_RegionMechanical()
            obj@IGA_Region();
        end

        function generateSpaces(obj)
            progressbar([obj.Name ': Generating function spaces: '])

            % temporary cell arrays
            spaces_mech = cell(1, obj.NumberPatches);
            for iPatch = 1:obj.NumberPatches
                progressbar(iPatch/obj.NumberPatches);
                scalar_spaces_mech = cell (obj.Meshes.msh_patch{iPatch}.rdim, 1);
                spacesGeo{iPatch} = obj.SpacesGeo.sp_patch{iPatch};
                for idim = 1:obj.Meshes.msh_patch{iPatch}.rdim
                    scalar_spaces_mech{idim} = spacesGeo{iPatch};
                end
                spaces_mech{iPatch} = sp_vector (scalar_spaces_mech, obj.Meshes.msh_patch{iPatch});
            end
            obj.Spaces = sp_multipatch(spaces_mech, obj.Meshes, obj.Interfaces, obj.BoundaryInterfaces);

            % init values
            obj.NumberDOF = obj.Spaces.ndof;
            obj.Displacement = zeros(obj.NumberDOF, 1);

            progressbar('finished');
        end

        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOF, obj.NumberDOF);
            Mlin = sparse(obj.NumberDOF, obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y) 
            Knonlin = sparse(obj.NumberDOF, obj.NumberDOF);
            for iMat = 1:numel(obj.Materials)
                if obj.Materials(iMat).Material.IsLinearMECH == false
                    warning("Nonlinear mechanical properties not yet implemented!")
                    % lambda = obj.Materials(iMat).Material.getLameLambda();
                    % mu = obj.Materials(iMat).Material.getLameMu();
                    % Knonlin = Knonlin - op_su_ev_mp(obj.Spaces, obj.Spaces, obj.Meshes, @(x,y) lambda*ones(size(x)), @(x,y) mu*ones(size(x)), obj.Materials(iMat).Patches);
                end
            end
            if nargout == 2
                Klin = sparse(obj.NumberDOF, obj.NumberDOF);
                for iMat = 1:numel(obj.Materials)
                    if obj.Materials(iMat).Material.IsLinearMECH == true
                        lambda = obj.Materials(iMat).Material.getLameLambda();
                        mu = obj.Materials(iMat).Material.getLameMu();
                        Klin = Klin - op_su_ev_mp(obj.Spaces, obj.Spaces, obj.Meshes, @(x,y) lambda*ones(size(x)), @(x,y) mu*ones(size(x)), obj.Materials(iMat).Patches);
                    end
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
            J = sparse(obj.NumberDOF, obj.NumberDOF);
            for iMat = 1:numel(obj.Materials)
                if obj.Materials(iMat).Material.IsLinearMECH == false
                    lambda = obj.Materials(iMat).Material.getLameLambda();
                    mu = obj.Materials(iMat).Material.getLameMu();
                    error("Nonlinear materials not yet added for mechanics!")
                end
            end
        end

        function postprocess(obj, ts, ys, ~) 
            obj.Solution.Time = ts;
            obj.Displacement = ys;
        end

        function calculateMagneticForces(obj, otherObj) %made from stiffness matrix from magnetic calc
            for iMat = 1:numel(obj.Materials)
                obj.RHS = obj.RHS + op_maxwell_force_mp(otherObj.Spaces, obj.Spaces, obj.Meshes, otherObj.MagneticPotential, obj.Materials(iMat).Material, obj.Materials(iMat).Patches);
            end
        end

        function sumForce(obj,patchList) % for testing
            for i=1:length(patchList)
                inds{i} = indicesForceSum(obj,patchList{i});
            end
            sortedF = obj.sortForce();
            for i=1:length(patchList)
                sum(sortedF(inds{i},1))
            end
        end

        function inds=indicesForceSum(obj,patches)
            inds=[];
            for p = patches
                inds = union(inds, obj.SpacesGeo.gnum{p});
            end
        end

        % Overwrite standard function for 2-dimensional input
        function [leftDOFsX, leftDOFsY, rightDOFsX, rightDOFsY] = getBoundaryDOFsperiodic(obj, boundaryNumbersLeft, boundaryNumbersRight)
            assert(numel(boundaryNumbersLeft) == numel(boundaryNumbersRight), "Number of left and right sides must be the same!");
            leftDOFsX = [];
            leftDOFsY = [];
            rightDOFsX = [];
            rightDOFsY = [];
            for iBnd = 1:numel(boundaryNumbersRight)
                % extract left boundary
                bndNrLeft = boundaryNumbersLeft(iBnd);
                patchLeft = obj.Boundaries(bndNrLeft).patches;
                sideLeft = obj.Boundaries(bndNrLeft).faces;
                localDOFsLeft = obj.Spaces.boundary.gnum{bndNrLeft};
                globalDOFsLeft = obj.Spaces.boundary.dofs(localDOFsLeft);
                nrbLeft = nrbextract(obj.Geometry(patchLeft).nurbs, sideLeft);
                % extract right boundary
                bndNrRight = boundaryNumbersRight(iBnd);
                patchRight = obj.Boundaries(bndNrRight).patches;
                sideRight = obj.Boundaries(bndNrRight).faces;
                localDOFsRight = obj.Spaces.boundary.gnum{bndNrRight};
                globalDOFsRight = obj.Spaces.boundary.dofs(localDOFsRight);
                nrbRight = nrbextract(obj.Geometry(patchRight).nurbs, sideRight);
                % check if mapping is reversed
                tol = 1e-10;
                if abs(vecnorm(nrbeval(nrbRight, 0)) - vecnorm(nrbeval(nrbLeft, 0))) < tol
                    leftDOFsX = union(leftDOFsX, globalDOFsLeft(1:end/2), 'stable');
                    leftDOFsY = union(leftDOFsY, globalDOFsLeft((end/2)+1:end), 'stable');
                    rightDOFsX = union(rightDOFsX, globalDOFsRight(1:end/2), 'stable');
                    rightDOFsY = union(rightDOFsY, globalDOFsRight((end/2)+1:end), 'stable');
                elseif abs(vecnorm(nrbeval(nrbRight, 0)) - vecnorm(nrbeval(nrbLeft, 1))) < tol
                    leftDOFsX = union(leftDOFsX, globalDOFsLeft(1:end/2), 'stable');
                    leftDOFsY = union(leftDOFsY, globalDOFsLeft((end/2)+1:end), 'stable');
                    rightDOFsX = union(rightDOFsX, flip(globalDOFsRight(1:end/2)), 'stable');
                    rightDOFsY = union(rightDOFsY, flip(globalDOFsRight((end/2)+1:end)), 'stable');
                else
                    error("Boundaries are not matching!")
                end
            end
        end

        function [dofsX, dofsY] = getBoundaryDOFs(obj, boundaryNumbers)
            dofsX = [];
            dofsY = [];
            for bnd = boundaryNumbers
                localDOFS = obj.Spaces.boundary.gnum{bnd};
                globalDOFS = obj.Spaces.boundary.dofs(localDOFS);
                dofsX = union(dofsX, globalDOFS(1:end/2));
                dofsY = union(dofsY, globalDOFS((end/2)+1:end));
            end
            if nargout == 1
                dofsX = union(dofsX, dofsY);    % if all dofs are wanted, combine
            end
        end

        function plotDeformation(obj, scale)
            if ~exist("scale", "var")
                scale = 1;
            end
            obj.calculatePlotPointsDeform(scale);

            obj.FigureDeformation = figure('Name', 'Deformation Plot', 'NumberTitle', 'off', 'Position', [0 0 800 500]);
            hold on
            axis equal
            obj.plotPatchesDeform();
            obj.plotBoundariesDeform(false);
            xlim(obj.PlotLimitsX);
            ylim(obj.PlotLimitsY);
            drawnow
        end

        function calculatePlotPointsDeform(obj, scale)
            if ~exist("scale", "var")
                scale = 1;
            end

            for iPatch = 1:obj.NumberPatches
                geo_def= geo_deform (scale*obj.Displacement(obj.Spaces.gnum{iPatch}), obj.Spaces.sp_patch{iPatch}, obj.Geometry(iPatch));
                obj.Geometry(iPatch).nurbsDeform = geo_def.nurbs;
%                 asdf(iPatch) = geo_def.nurbs;
            end

%             [~, obj.Boundaries, obj.Interfaces, ~, obj.BoundaryInterfaces] = mp_geo_load(asdf, 1e-8);

            for iPatch = 1:obj.NumberPatches
                pnts = obj.getGeoPlotPoints(obj.Geometry(iPatch).nurbsDeform, obj.Geometry(iPatch).PlotPointsParam);
                obj.Geometry(iPatch).PlotPointsDeform = pnts(:, 1);
                % update interfaces
                for iInt = 1:numel(obj.Interfaces)
                    if obj.Interfaces(iInt).patch1 == iPatch
                        obj.Interfaces(iInt).PlotPointsDeform = pnts(:, obj.Interfaces(iInt).side1+1);
                    end
                end
                % update boundaries
                for iBnd = 1:numel(obj.Boundaries)
                    if obj.Boundaries(iBnd).patches == iPatch
                        obj.Boundaries(iBnd).PlotPointsDeform = pnts(:, obj.Boundaries(iBnd).faces+1);
                    end
                end
            end
        end

        function plotPatchesDeform(obj)
            for iPatch = 1:obj.NumberPatches
                surf(obj.Geometry(iPatch).PlotPointsDeform{1}, obj.Geometry(iPatch).PlotPointsDeform{2}, zeros(size(obj.Geometry(iPatch).PlotPointsDeform{1})), ...
                    "EdgeColor", "none", "FaceColor", obj.Geometry(iPatch).PlotColor, "FaceAlpha", obj.Geometry(iPatch).PlotAlpha);
            end
        end

        function plotBoundariesDeform(obj, withMaterial)
            if ~exist("withMaterial", "var")
                withMaterial = false;
            end

            if withMaterial
                LW = 1.5;
            else
                LW = 0.5;
            end

            for iInt = 1:numel(obj.Interfaces)
                if obj.Geometry(obj.Interfaces(iInt).patch1).Material ~= obj.Geometry(obj.Interfaces(iInt).patch2).Material
                    plot(obj.Interfaces(iInt).PlotPointsDeform{1}, obj.Interfaces(iInt).PlotPointsDeform{2}, "Color", obj.Interfaces(iInt).PlotColor, "LineWidth", LW);
                elseif ~withMaterial
                    plot(obj.Interfaces(iInt).PlotPointsDeform{1}, obj.Interfaces(iInt).PlotPointsDeform{2}, "Color", obj.Interfaces(iInt).PlotColor);
                end
            end
            for iBnd = 1:numel(obj.Boundaries)
                plot(obj.Boundaries(iBnd).PlotPointsDeform{1}, obj.Boundaries(iBnd).PlotPointsDeform{2}, "Color", obj.Boundaries(iBnd).PlotColor, "LineWidth", LW);
            end
        end

        function forces = sortForce(obj)
            for iPatch = 1:obj.NumberPatches
                mechDofs = obj.Spaces.gnum{iPatch};
                mechDofs = reshape(mechDofs, [], 1);
                magDofs = obj.SpacesGeo.gnum{iPatch};

                forces(magDofs, 1) = obj.RHS(mechDofs(1:end/2));
                forces(magDofs, 2) = obj.RHS(mechDofs(end/2+1:end));
            end
        end

        function plotForce(obj)
            sortedForce = obj.sortForce();
            figure()
            set(groot, 'defaultAxesTickLabelInterpreter','latex');
            set(groot, 'defaultLegendInterpreter','latex');
            clf
            hold on
            samp = {linspace(0, 1, 20), linspace(0, 1, 20)};
            [u_eval, F_geo] = mp_eval(double(sortedForce(:,1)), obj.SpacesGeo, obj.Geometry, samp);
            for iPatch = 1:numel(u_eval)
                [X, Y] = deal (squeeze(F_geo{iPatch}(1,:,:)), squeeze(F_geo{iPatch}(2,:,:)));
                s = surf (X, Y, u_eval{iPatch});%, 'FaceColor','interp','EdgeColor',[1,1,1]*0.3,'EdgeAlpha',0.2);
            end
            colormap parula
            grid off
            Fs = 14;
            set(gca, "FontSize", Fs)
            view([0,90]);
            colorbar;
            view(-25, 35)
            title("Nodal force - x direction")

            figure()
            set(groot, 'defaultAxesTickLabelInterpreter','latex');
            set(groot, 'defaultLegendInterpreter','latex');
            clf
            hold on
            samp = {linspace(0, 1, 20), linspace(0, 1, 20)};
            [u_eval, F_geo] = mp_eval(double(sortedForce(:,2)), obj.SpacesGeo, obj.Geometry, samp);
            for iPatch = 1:numel(u_eval)
                [X, Y] = deal (squeeze(F_geo{iPatch}(1,:,:)), squeeze(F_geo{iPatch}(2,:,:)));
                s = surf (X, Y, u_eval{iPatch});%;, 'FaceColor','interp','EdgeColor',[1,1,1]*0.3,'EdgeAlpha',0.2);
            end
            colormap parula
            grid off
            Fs = 14;
            set(gca, "FontSize", Fs)
            view([0,90]);
            colorbar;
            view(-25, 35)
            title("Nodal force - y direction")
        end

        function plotVonMises(obj, cols)
            figure
            hold on
            if ~exist("cols", "var")
                cols = [0, 500];
            end
            vtk_pts = {linspace(0, 1, 21), linspace(0, 1, 21)};
            for iMat = 1:numel(obj.Materials)

                for iSrf = obj.Materials(iMat).Patches
                    uloc = obj.Displacement(obj.Spaces.gnum{iSrf});
                    [eu, F] = sp_eval (uloc, obj.Spaces.sp_patch{iSrf}, obj.Geometry(iSrf), vtk_pts, {'value', 'stress'}, ...
                        @(x,y) ones(size(x))*obj.Materials(iMat).Material.getLameLambda(), @(x,y) ones(size(x))*obj.Materials(iMat).Material.getLameMu());
                    [X, Y]  = deal (squeeze(F(1,:,:)), squeeze(F(2,:,:)));
                    sigxx = squeeze(eu{2}(1,1,:,:));
                    sigxy = squeeze(eu{2}(1,2,:,:));
                    sigyy = squeeze(eu{2}(2,2,:,:));
                    sigmises = sqrt(sigxx.*sigxx+sigyy.*sigyy-sigxx.*sigyy+3*sigxy.*sigxy) / 1e6;
                    %         surf (X, Y, squeeze(eu{2}(1,1,:,:)))
                    %         s = surf (X, Y, sigmises);
                    %                     cols = linspace(0,0.5,20);
                    %                     [~, s] = contourf(X,Y,sigmises, cols);
                    [~, s] = contourf(X,Y,sigmises, 'LevelList', linspace(cols(1), cols(2), 20));
                    set(s, 'LineColor', 'none')
                    %         view(2); axis equal; shading interp; colorbar;
                    title ('Stress component \sigma_{mises}')
                end
            end
            % shading interp
            axis equal
            c = colorbar;
            clim(cols);
            c.Label.String = "Stress (MPa)";
        end

    end
end