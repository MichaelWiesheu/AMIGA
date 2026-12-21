% EXC_CentrifugalForce: centrifugal forces given by rotational speed
%
% INPUT:
%
%   material            MAT_Mechanical
%   regionNumbers       if only certain region numbers of the material are affected
%   omega               angular rotation speed in rad/s
%
%
% OUTPUT:
%
%   obj:    EXC_CentrifugalForce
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


classdef EXC_CentrifugalForce < EXC
    properties
        Omega;
    end

    methods
        function obj = EXC_CentrifugalForce(material, regionNumbers, omega)
            arguments
                material MAT_Mechanical
                regionNumbers 
                omega 
            end
            obj@EXC(material, regionNumbers);
            obj.Omega = omega;
            % m_r_omega2 = @(x,y) material.getDensity()*omega^2 .* cat(1, reshape (cos(atan2(y,x)).* sqrt(x.^2 + y.^2), [1, size(x)]), reshape (sin(atan2(y,x)).* sqrt(x.^2 + y.^2), [1, size(x)]));
            m_r_omega2 = @(x,y) material.getDensity()*omega^2 .* cat(1, reshape (x, [1, size(x)]), reshape (y, [1, size(x)]));
            obj.setValue(m_r_omega2);
        end
    end
end