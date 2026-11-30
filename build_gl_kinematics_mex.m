function build_gl_kinematics_mex()
%BUILD_GL_KINEMATICS_MEX Build the optional MATLAB water-column solver.
% A MATLAB-supported C++17 compiler is required. The solver uses MATLAB FFTs.
root = fileparts(mfilename('fullpath'));
source = fullfile(root,'cpp','kinematics');
flags = 'CXXFLAGS=$CXXFLAGS -std=c++17';
if ispc
    flags = 'COMPFLAGS=$COMPFLAGS /std:c++17';
end
mex('-R2018a',flags,'-outdir',fullfile(root,'src'), ...
    fullfile(source,'gl_kinematics_mex.cpp'),fullfile(source,'gl_kinematics.cpp'));
end
