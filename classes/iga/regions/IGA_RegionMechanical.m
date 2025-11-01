classdef IGA_RegionMechanical < IGA_Region

    properties

    end

    methods

        function obj = IGA_RegionMechanical(subdivisions, degrees, length, args)
            arguments
                subdivisions (1, 2) double  = [5, 5];
                degrees (1, 2) double = [2, 2];
                length (1, 1) double = 1;
                args.DegreeQuadrature = degrees + [1, 1];
            end
            obj@IGA_Region(subdivisions, degrees, length, "DegreeQuadrature", args.DegreeQuadrature);
        end

        function generateSpaces(obj)
            progressbar([obj.Name ': Generating function spaces: '])

            % pre-evaluated spaces
            obj.SpacesEval  = cell (1, obj.NumberPatches);

            % temporary cell arrays
            spaces  = cell (1, obj.NumberPatches);
            for iPatch = 1:obj.NumberPatches
                [knots, ~] = kntrefine (obj.Geometry(iPatch).nurbs.knots, obj.SubdivisionsPatches-1, obj.FormFunctionDegree, obj.FormFunctionDegree - 1);
                scalar_spaces_mech = cell (obj.Meshes.msh_patch{iPatch}.rdim, 1);
                for idim = 1:obj.Meshes.msh_patch{iPatch}.rdim
                    scalar_spaces_mech{idim} = sp_bspline(knots, obj.FormFunctionDegree, obj.Meshes.msh_patch{iPatch});
                    % scalar_spaces_mech{idim} = sp_nurbs(obj.Geometry(iPatch).nurbs, obj.Meshes.msh_patch{iPatch});
                end
                spaces{iPatch} = sp_vector(scalar_spaces_mech, obj.Meshes.msh_patch{iPatch});

                obj.SpacesEval{iPatch}  = sp_precompute(spaces{iPatch}, obj.MeshesEval{iPatch}, 'value', true, 'gradient', true);
                progressbar(iPatch/obj.NumberPatches);
            end
            obj.Spaces  = sp_multipatch(spaces, obj.Meshes, obj.PatchInterfaces, obj.BoundaryInterfaces);

            % init values
            obj.PlotValuesNeedUpdate = true;

            progressbar('finished');
        end

        % function [Knonlin, Klin] = StiffnessMatrix(obj, t, y) 
        %     Knonlin = sparse(obj.NumberDOF, obj.NumberDOF);
        %     Klin = sparse(obj.NumberDOF, obj.NumberDOF);
        %     for iMat = 1:numel(obj.Regions)
        %         patches = obj.Regions(iMat).Patches;
        %         nu = obj.Regions(iMat).Material.getPoissonRatio();
        %         E = obj.Regions(iMat).Material.getYoungsModulus();
        %         lambda = nu*E/((1+nu)*(1-2*nu));
        %         mu = E/(2*(1+nu));
        %         Klin = Klin - obj.Length*op_su_ev_mp(obj.Spaces, obj.Spaces, obj.Meshes, @(x,y) lambda*ones(size(x)), @(x,y) mu*ones(size(x)), patches);
        %     end
        % end
        % 
        % function [Fnonlin, Flin] = ForceVector(obj, t, y)
        %     Fnonlin = sparse(obj.NumberDOF, 1);
        %     Flin = sparse(obj.NumberDOF, 1);
        %     for iMat = 1:numel(obj.Regions)
        %         patches = obj.Regions(iMat).Patches;
        %         rho = obj.Regions(iMat).Material.getRho();
        %         omega = 15000;
        %         m_r_omega2 = @(x,y) rho*omega^2 .* cat(1, reshape (cos(atan2(y,x)).* sqrt(x.^2 + y.^2), [1, size(x)]), reshape (sin(atan2(y,x)).* sqrt(x.^2 + y.^2), [1, size(x)]));
        %         Flin = Flin + obj.Length*op_f_v_mp(obj.Spaces, obj.Meshes, m_r_omega2, patches);
        %     end
        % end


        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            obj.Solution.Displacement = ys;
        end

        function plotScalar(obj, value, t, args)
            arguments
                obj IGA_RegionMechanical;
                value {mustBeMember(value, ["Displacement", "DisplacementX", "DisplacementY", "StressVonMises", "StressX", "StressY", "EnergyDensity"])};
                t=0;
                args.FigureName = value;
                args.ValueName = value;
                args.StoreName = "Scalar";
                args.EdgeColor  = "none";
                args.Shading {mustBeMember(args.Shading, ["interp", "flat"])} = "interp";
                args.Patches = 1:obj.NumberPatches;
                args.FlattenPlot (1,1) logical = false;
                args.AbsoluteValues (1,1) logical = false
                args.Scaling = 1;
                args.FocusFigure (1,1) logical = true;
                args.DisplacementScaling = 0;
            end
            obj.checkPlotValues();
            obj.checkRotationUpdate(t);

            if isempty(obj.Solution.Time)
                error("Run a solver before plotting results")
            end

            obj.PlotTool.initializeScalar(args.FigureName, args.ValueName, args.StoreName, vertcat(obj.Geometry.PlotDimensions), args.FocusFigure);

            for patch = args.Patches
                mat = obj.Regions(obj.Geometry(patch).Region).Material;
                reg = obj.Geometry(patch).Region;
                dofs = obj.Spaces.gnum{patch};
                if isscalar(obj.Solution.Time)
                    upatch = obj.Solution.Displacement(dofs);
                    % tpatchPrime = obj.Solution.TemperaturePrime(dofs);
                else
                    upatch = interp1(obj.Solution.Time, obj.Solution.Displacement(dofs,:)', t)';
                    % tpatchPrime = interp1(obj.Solution.Time, obj.Solution.TemperaturePrime(dofs,:)', t)';
                end
                % evaluation always at unrotated geometry
                pnts = obj.getGeoPlotPoints(obj.Geometry(patch).nurbs, obj.Geometry(patch).PlotPointsParam, 0);
                xEval = reshape(pnts{1,1}, [], 1); yEval = reshape(pnts{2,1}, [], 1);

                if args.DisplacementScaling ~= 0
                    ux = args.DisplacementScaling*postprocess_mechanical(obj.Geometry(patch).PlotSpaceScalar, upatch, "DisplacementX");
                    uy = args.DisplacementScaling*postprocess_mechanical(obj.Geometry(patch).PlotSpaceScalar, upatch, "DisplacementY");
                else
                    ux = zeros(size(xEval));
                    uy = zeros(size(yEval));
                end

                % choose correct value
                switch value
                    case "Displacement"
                        PlotValue = postprocess_mechanical(obj.Geometry(patch).PlotSpaceScalar, upatch, "Displacement");
                    case "DisplacementX"
                        PlotValue = postprocess_mechanical(obj.Geometry(patch).PlotSpaceScalar, upatch, "DisplacementX");
                    case "DisplacementY"
                        PlotValue = postprocess_mechanical(obj.Geometry(patch).PlotSpaceScalar, upatch, "DisplacementY");
                    case "StressVonMises"
                        strain = postprocess_mechanical(obj.Geometry(patch).PlotSpaceScalar, upatch, "Strain");
                        stress = mat.getStress(strain);
                        sigxx = stress(1,:);
                        sigyy = stress(2,:);
                        sigxy = stress(3,:);
                        PlotValue = sqrt(sigxx.*sigxx+sigyy.*sigyy-sigxx.*sigyy+3*sigxy.*sigxy) / 1e6;
                    case "StressX" 
                        strain = postprocess_mechanical(obj.Geometry(patch).PlotSpaceScalar, upatch, "Strain");
                        stress = mat.getStress(strain);
                        PlotValue = stress(1,:) / 1e6;
                    case "StressY"
                        strain = postprocess_mechanical(obj.Geometry(patch).PlotSpaceScalar, upatch, "Strain");
                        stress = mat.getStress(strain);
                        PlotValue = stress(2,:) / 1e6;
                end
                obj.PlotTool.setScalar(args.FigureName, args.ValueName, args.StoreName, patch, "XData", xEval+ux, ...
                    "YData", yEval+uy, "ZData", PlotValue, "CData", PlotValue, "flat", args.FlattenPlot, "absolute", args.AbsoluteValues, "scaling", args.Scaling);
                % % obj.PlotTool.setScalar(args.FigureName, args.ValueName, args.StoreName, patch, "XData", obj.Geometry(patch).PlotPoints{1}, ...
                % %     "YData", obj.Geometry(patch).PlotPoints{2}, "ZData", PlotValue, "CData", PlotValue, "flat", args.FlattenPlot, "absolute", args.AbsoluteValues, "scaling", args.Scaling);
            end

            obj.PlotTool.updateScalar(args.FigureName, args.ValueName, args.StoreName, "Shading", args.Shading, "EdgeColor", args.EdgeColor);
        end

        function plotDisplacement(obj, t, args)
            arguments
                obj
                t = 0
                args.cLimits = [-Inf, Inf];
                args.Limits {mustBeMember(args.Limits, ["auto", "manual", "method", "mode", "padded", "tickaligned", "tight"])} = "tight";
            end

            obj.plotScalar("Displacement", t, "FlattenPlot", true, "TempOffset", 273.15);
            hold on
            obj.plotBoundary(t, "Displacement", "Displacement", "ColorInterfaces", [1,1,1]*0.3);

            c = colorbar();
            c.TickLabelInterpreter = 'latex';
            c.Label.Interpreter = 'latex';
            c.Label.String = 'TBD ($^\circ C$)';
            c.FontSize = 18;
            c.Label.FontSize = 20;
            % set(c, "Visible", "off");
            clim(args.cLimits);
            set(gca,'DataAspectRatio', [1 1 1e3])
            xlim(args.Limits);
            ylim(args.Limits);
            drawnow();
        end

        % overwrite standard function for 2-dimensional spaces
        function calculatePlotValues(obj)
            progressbar([obj.Name ': Calculating function space at plot points: '])
            for iPatch = 1:obj.NumberPatches
                for iDim = 1:2
                    [obj.Geometry(iPatch).PlotMeshScalar, spaces_scalar{iDim}] = sp_eval_pnts(obj.Spaces.sp_patch{iPatch}.scalar_spaces{iDim}, obj.Geometry(iPatch), obj.Geometry(iPatch).PlotPointsParam); 
                end
                obj.Geometry(iPatch).PlotSpaceScalar = sp_vector(spaces_scalar, obj.Geometry(iPatch).PlotMeshScalar);
                progressbar(iPatch/obj.NumberPatches);
            end
            progressbar('finished');
        end

        % overwrite standard function for 2-dimensional spaces
        function calculatePlotValuesVector(obj)
            progressbar([obj.Name ': Calculating function space at vector plot points: '])
            for iPatch = 1:obj.NumberPatches
                for iDim = 1:2
                    [obj.Geometry(iPatch).PlotMeshVector, spaces_scalar{iDim}] = sp_eval_pnts(obj.Spaces.sp_patch{iPatch}.scalar_spaces{iDim}, obj.Geometry(iPatch), obj.Geometry(iPatch).PlotPointsVectorParam); 
                end
                obj.Geometry(iPatch).PlotSpaceVector = sp_vector(spaces_scalar, obj.Geometry(iPatch).PlotMeshVector);
                progressbar(iPatch/obj.NumberPatches);
            end
            progressbar('finished');
        end

        % Overwrite standard function for 2-dimensional spaces
        function [leftDOFsX, leftDOFsY, rightDOFsX, rightDOFsY] = getBoundaryDOFsperiodic(obj, boundaryNumbersLeft, boundaryNumbersRight)
            assert(numel(boundaryNumbersLeft) == numel(boundaryNumbersRight), "Number of left and right sides must be the same!");
            leftDOFsX = [];
            leftDOFsY = [];
            rightDOFsX = [];
            rightDOFsY = [];
            for iBnd = 1:numel(boundaryNumbersRight)
                % extract left boundary
                bndNrLeft = boundaryNumbersLeft(iBnd);
                patchLeft = obj.PatchBoundaries(bndNrLeft).patches;
                sideLeft = obj.PatchBoundaries(bndNrLeft).faces;
                localDOFsLeft = obj.Spaces.boundary.gnum{bndNrLeft};
                globalDOFsLeft = obj.Spaces.boundary.dofs(localDOFsLeft);
                nrbLeft = nrbextract(obj.Geometry(patchLeft).nurbs, sideLeft);
                % extract right boundary
                bndNrRight = boundaryNumbersRight(iBnd);
                patchRight = obj.PatchBoundaries(bndNrRight).patches;
                sideRight = obj.PatchBoundaries(bndNrRight).faces;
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
    end
end