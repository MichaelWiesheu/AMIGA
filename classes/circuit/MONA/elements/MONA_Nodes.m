% MONA_Nodes: nodes for a MONA simulation. They have no contributions, but
% serve as external DOFs for connected elements. Automatically generated in
% a MONA system.
%
%   Nodes = MONA_Nodes();
%
% OUTPUT:
%
%   obj:    MONA_Nodes
%
% Copyright (C) 2026 Michael Wiesheu
%
%    This program is free software: you can redistribute it and/or modify
%    it under the terms of the GNU General Public License as published by
%    the Free Software Foundation, either version 3 of the License, or
%    (at your option) any later version.

%    This program is distributed in the hope that it will be useful, 
%    but WITHOUT ANY WARRANTY; without even the implied warranty of
%    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%    GNU General Public License for more details.
%
%    You should have received a copy of the GNU General Public License
%    along with this program.  If not, see <http://www.gnu.org/licenses/>.

classdef MONA_Nodes < MONA_Element
    properties
        NodeNumbers = [];   % numbers of circuit nodes
    end

    methods
        function obj = MONA_Nodes()
            obj.NumberDOFext = 0;
            obj.NumberDOF = 0;
            BC_Dirichlet(obj, 1); % zeroPotential, automatically added to node with first index
        end

        function [indNodes, indNewNodes] = addNodes(obj, nodes)
            newNodes = setdiff(nodes, obj.NodeNumbers, 'stable');
            obj.NodeNumbers = [obj.NodeNumbers, newNodes];
            obj.NumberDOF = numel(obj.NodeNumbers);
            indNodes = obj.getNodeIndices(nodes);
            indNewNodes = obj.getNodeIndices(newNodes);
            % Update Zero-Potential Condition for new independent DOFs
            obj.BoundaryConditions(1).BoundaryCondition.KeepDOFs = setdiff(1:obj.NumberDOF, obj.BoundaryConditions(1).BoundaryCondition.RemoveDOFs);
            obj.BoundaryConditions(1).BoundaryCondition.CK = sparse(numel(obj.BoundaryConditions(1).BoundaryCondition.RemoveDOFs), numel(obj.BoundaryConditions(1).BoundaryCondition.KeepDOFs));
        end

        function setZeroPotentialNode(obj, nodeNumber)
            rDofs = obj.getNodeIndices(nodeNumber);
            kDofs = setdiff(1:obj.NumberDOF, rDofs);
            obj.BoundaryConditions(1).BoundaryCondition.RemoveDOFs = rDofs;
            obj.BoundaryConditions(1).BoundaryCondition.KeepDOFs = kDofs;
        end

        function nodesIndices = getNodeIndices(obj, nodeNumber)
            [~, ~, nodesIndices] = intersect(nodeNumber, obj.NodeNumbers, 'stable');
            nodesIndices = reshape(nodesIndices, 1, []);
            assert(numel(nodeNumber) == numel(nodesIndices), 'MONA_Nodes: You are trying to access a node which has not been added!');
        end

        %%%%%%%% element equations: Nodes have no contribution
        function [Mnonlin, Mlin] = MassMatrix(obj, t, y)
            Mnonlin = sparse(obj.NumberDOF, obj.NumberDOF);
            Mlin = sparse(obj.NumberDOF, obj.NumberDOF);
        end

        function [Knonlin, Klin] = StiffnessMatrix(obj, t, y)
            Knonlin = sparse(obj.NumberDOF, obj.NumberDOF);
            Klin = sparse(obj.NumberDOF, obj.NumberDOF);
        end

        function [Fnonlin, Flin] = ForceVector(obj, t, y)
            Fnonlin = sparse(obj.NumberDOF, 1);
            Flin = sparse(obj.NumberDOF, 1);
        end
        
        function J = JacobianMatrix(obj, t, y)
            J = sparse(obj.NumberDOF, obj.NumberDOF);
        end
        
        function postprocess(obj, ts, ys, ~)
            obj.Solution.Time = ts;
            obj.Solution.NodePotenials = ys;
        end
        
        function plotSolution(obj)
            figure();
            sgt = sgtitle(obj.Name);
            sgt.Interpreter = "none";
            plot(obj.Solution.Time, obj.Solution.NodePotenials)
            title("Magnetic Node Potential")
            ylabel("Magnetic Potential (Vs)")
            xlabel("Time (s)");
            legend("Node "+string(obj.NodeNumbers));
            grid on
        end
    end
end

