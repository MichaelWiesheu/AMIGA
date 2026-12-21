% OPT_Element_2nd: abstract optimization element that extends the basic EQS_Element class by second order derivatives
%
% OUTPUT:
%
%   obj:    OPT_Element_2nd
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


classdef OPT_Element_2nd < OPT_Element
    properties (Access = public)
        
    end

    methods (Abstract)
        % Lxx = zeros    [#nOptParam, #nOptParam, #nOptResponses] 
        Lxx = function_Lxx(obj, t, x, y, z)
        % Lxy = sptensor [#nOptParam, #nDOF, #nOptResponses] 
        Lxy = function_Lxy(obj, t, x, y, z)
        % Lyy = sptensor [#nDOF, #nDOF, #nOptResponses] 
        Lyy = function_Lyy(obj, t, x, y, z)
    end
end