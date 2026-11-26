% IGA_BC: general extension class for IGA boundary conditions. 
%
% OUTPUT:
%
%   obj:    IGA_BC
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

classdef IGA_BC < handle
    properties (Access = public)
        PlotColor;
        PlotAlpha = 1;
        BoundaryPatchNumbers = [];
    end

    methods (Access = public)
        function col = getPlotColor(obj)
            col = obj.PlotColor;
        end

        function alpha = getPlotAlpha(obj)
            alpha = obj.PlotAlpha;
        end
    end
end