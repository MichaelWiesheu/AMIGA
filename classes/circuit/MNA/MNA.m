% MNA: specific Equation System for Modified Nodal Analysis
%
%   MNA = MNA();
%
% OUTPUT:
%
%   obj:    MNA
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

classdef  MNA < EQS_System
    properties
        Nodes
    end
    
    methods 
        function obj = MNA()
            obj.NumberDOF = 0;
            obj.Nodes = MNA_Nodes();
            obj.Elements = struct('Element', {obj.Nodes}, 'Indices', {[]}, 'IndicesExt', {[]}, 'IndicesInt', {[]});
        end

        function addElement(obj, element, nodes)
            % extends the addElement function from EQS_System and adds not yet existing nodes and names the elements
            arguments
                obj 
                element MNA_Element;
                nodes 
            end
            idxNodes = obj.addNodes(nodes);
            element.addExternalElement(obj.Nodes, idxNodes)

            addElement@EQS_System(obj, element);
            % Set element name
            if isempty(element.Name)
                numElements = sum(cellfun(@(c) isa(c, class(element)), {obj.Elements.Element}));
                element.Name = [num2str(class(element)) '_' num2str(numElements)];
            end
        end

        function idxNodes = addNodes(obj, nodes)
            [idxNodes, idxNewNodes] = obj.Nodes.addNodes(nodes);
            obj.Elements(1).IndicesInt = [obj.Elements(1).IndicesInt, obj.NumberDOF + (1:numel(idxNewNodes))];
            obj.Elements(1).Indices = obj.Elements(1).IndicesInt;
            obj.NumberDOF = obj.NumberDOF + numel(idxNewNodes);
        end
    end
end


