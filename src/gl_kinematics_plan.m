function plan = gl_kinematics_plan(coeffs,Lx,Ly,Nx,Ny,t,rank)
%GL_KINEMATICS_PLAN Retain the fixed-reference potential at a selected time.
%   coeffs comes from gl_spectral_coefficients. rank defaults to 8 nodes per
%   branch. Use gl_spectral_kinematics to reuse the plan on several sections.
if nargin < 7, rank = 8; end
if ~isstruct(coeffs) || ~isscalar(coeffs) || ~isfield(coeffs,'api') ...
        || ~strcmp(coeffs.api,'green-laplace-spectral-v1')
    error('green_laplace:Coefficients','Input must come from gl_spectral_coefficients.');
end
validateattributes(Lx,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(Ly,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(Nx,{'numeric'},{'scalar','integer','even','positive'});
validateattributes(Ny,{'numeric'},{'scalar','integer','even','positive'});
validateattributes(t,{'numeric'},{'scalar','real','finite'});
validateattributes(rank,{'numeric'},{'scalar','integer','>=',4,'<=',16});
if exist('gl_kinematics_mex','file') ~= 3
    error('green_laplace:KinematicsBuild','Run build_gl_kinematics_mex once before using this interface.');
end
[phi,phi_t] = gl_kinematics_mex(coeffs,double(Lx),double(Ly),double(Nx),double(Ny),double(t),double(rank));
[X,Y] = meshgrid((0:Nx-1)*(Lx/Nx),(0:Ny-1)*(Ly/Ny));
[kx,ky] = meshgrid((2*pi/Lx)*[0:Nx/2-1,-Nx/2:-1],(2*pi/Ly)*[0:Ny/2-1,-Ny/2:-1]);
plan = struct('x',X,'y',Y,'kx',kx,'ky',ky,'depth',coeffs.h, ...
    'phi',{phi},'phi_t',{phi_t},'rank',rank,'time',t);
end
