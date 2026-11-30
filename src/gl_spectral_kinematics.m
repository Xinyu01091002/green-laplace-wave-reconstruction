function result = gl_spectral_kinematics(plan,z,x,y)
%GL_SPECTRAL_KINEMATICS Water-column fields from a GL kinematics plan.
%   r = gl_spectral_kinematics(plan,z) evaluates horizontal FFT planes.
%   r = gl_spectral_kinematics(plan,z,x,y) evaluates broadcastable points.
%   z=0 is still water level and p is the unsteady term -d(phi)/dt.
h = plan.depth;
if nargin ~= 2 && nargin ~= 4
    error('green_laplace:KinematicsCoordinates','Supply both x and y, or omit both.');
end
validateattributes(z,{'numeric'},{'real','finite','>=',-h,'<=',0});
k = hypot(plan.kx,plan.ky);
fft_grid = nargin == 2;
if fft_grid
    validateattributes(z,{'numeric'},{'vector','nonempty'});
    z = reshape(z,1,1,[]);
    x = plan.x + zeros(size(z));
    y = plan.y + zeros(size(z));
    [transfer,transfer_z] = vertical_transfer(k,z,h);
    z = z + zeros(size(plan.x));
else
    validateattributes(x,{'numeric'},{'real','finite'});
    validateattributes(y,{'numeric'},{'real','finite'});
    shape = size(x + y + z);
    x = x + zeros(shape);
    y = y + zeros(shape);
    z = z + zeros(shape);
end
names = {'phi','u','v','w','p'};
result = struct('x',x,'y',y,'z',z,'components',struct());
for j = 1:numel(names)
    result.(names{j}) = zeros(size(z));
end
for n = 1:numel(plan.phi)
    phi = plan.phi{n};
    phi_t = plan.phi_t{n};
    if fft_grid
        f = transfer .* phi;
        spectra = {f,1i*plan.kx.*f,1i*plan.ky.*f,transfer_z.*phi,-transfer.*phi_t};
        fields = cellfun(@(a) real(ifft2(a)),spectra,'UniformOutput',false);
    else
        fields = point_fields(phi,phi_t,plan.kx,plan.ky,k,h,x,y,z);
    end
    for j = 1:numel(names)
        name = names{j};
        result.components.(sprintf('%s%d%d',name,n,n)) = fields{j};
        result.(name) = result.(name) + fields{j};
    end
end
end

function fields = point_fields(phi,phi_t,kx,ky,k,h,x,y,z)
nfft = numel(phi);
active = (phi~=0 | phi_t~=0);
kx = kx(active).';
ky = ky(active).';
k = k(active).';
phi = phi(active)/nfft;
phi_t = phi_t(active)/nfft;
coefficients = [phi,1i*kx.'.*phi,1i*ky.'.*phi,-phi_t];
rows = zeros(numel(z),5);
chunk = max(1,floor(262144/max(1,numel(k))));
for start = 1:chunk:numel(z)
    ix = (start:min(numel(z),start+chunk-1)).';
    phase = exp(1i*(reshape(x(ix),[],1)*kx + reshape(y(ix),[],1)*ky));
    [transfer,transfer_z] = vertical_transfer(k,reshape(z(ix),[],1),h);
    rows(ix,[1 2 3 5]) = real((phase.*transfer)*coefficients);
    rows(ix,4) = real((phase.*transfer_z)*phi);
end
fields = arrayfun(@(j) reshape(rows(:,j),size(z)),1:5,'UniformOutput',false);
end

function [a,az] = vertical_transfer(k,z,h)
decay = exp(k.*z)./(1+exp(-2*k*h));
reflection = -2*k.*(z+h);
a = decay.*(1+exp(reflection));
az = -k.*decay.*expm1(reflection);
end
