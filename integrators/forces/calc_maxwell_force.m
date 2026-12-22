% function T = calc_maxwell_force(interface, args)
%     arguments
%         interface {mustBeA(interface, 'IGA_CouplingInterface')};
%         args.MaterialParameter = 1/(4*pi*1e-7);
%     end
% 
%     a = interface.Region.Solution.Values;
%     a_bnd = a(interface.BoundarySpace.gnum, :);
%     T = args.MaterialParameter * interface.Region.Length * int_Br_Bt_dGamma(interface.BoundarySpace, interface.BoundaryMesh, a_bnd);
% end