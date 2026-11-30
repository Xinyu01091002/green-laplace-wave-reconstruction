function test_gl_kinematics(csv)
%TEST_GL_KINEMATICS Validate FFT planes and arbitrary sections independently.
% Supply a path to export the three-wave plane for cross-language checks.
setup_green_laplace;
test_stokes;
test_three_waves;
fprintf('MATLAB GL kinematics tests passed.\n');

    function test_stokes
        g=9.81; h=1.5; k=sqrt(2); kh=k*h;
        a=0.06+0.02i; t=0.27;
        omega=sqrt(g*k*tanh(kh));
        coeffs=gl_spectral_coefficients(3,g,h,real(a),imag(a),1,1,0,0);
        plan=gl_kinematics_plan(coeffs,2*pi,2*pi,24,20,t);
        sh=sinh(kh);
        phi0=[-1i*g*a/omega, ...
            -3i*omega*a^2*cosh(2*kh)/(8*sh^4), ...
            1i*omega*k*a^3*(-11+2*cosh(2*kh))*cosh(3*kh)/(64*sh^7)];
        planes={gl_spectral_kinematics(plan,[-0.2,-0.9,-h]), ...
            gl_spectral_kinematics(plan,linspace(-h,0,9).',0.37,plan.y(:,1).'+0.11), ...
            gl_spectral_kinematics(plan,-0.6*h+0.2*h*plan.x/(2*pi),plan.x+0.11,plan.y+0.31)};
        names={'phi','u','v','w','p'};
        for ip=1:numel(planes)
            r=planes{ip};
            for n=1:3
                q=n*k;
                phase=exp(1i*n*(r.x+r.y-omega*t));
                phi=phi0(n)*phase.*cosh(q*(r.z+h))/cosh(q*h);
                expected={real(phi),real(1i*n*phi),real(1i*n*phi), ...
                    q*tanh(q*(r.z+h)).*real(phi),real(1i*n*omega*phi)};
                for j=1:numel(names)
                    value=r.components.(sprintf('%s%d%d',names{j},n,n));
                    assert(max(abs(value-expected{j}),[],'all')<5e-12);
                end
            end
        end
        assert(isequal(size(planes{1}.phi),[20 24 3]));
        assert(nnz(planes{1}.w(:,:,3))==0);
    end

    function test_three_waves
        g=9.81; h=1.8; t=0.43; z=-0.37; L=2*pi/0.4;
        kx=0.4*[1,2,3];
        ky=0.4*[0,1,-2];
        a=[0.12+0.03i,0.09-0.04i,0.08+0.02i];
        coeffs=gl_spectral_coefficients(3,g,h,real(a),imag(a),kx,ky,0,0);
        plan=gl_kinematics_plan(coeffs,L,L,32,32,t);
        r=gl_spectral_kinematics(plan,z);
        points=gl_spectral_kinematics(plan,z,plan.x(1:3:end,1:3:end),plan.y(1:3:end,1:3:end));
        names={'phi','u','v','w','p'};
        for j=1:numel(names)
            actual=r.(names{j});
            assert(max(abs(points.(names{j})-actual(1:3:end,1:3:end)),[],'all')<2e-14);
        end
        omega=sum(coeffs.intrinsic_omega);
        q=hypot(sum(kx),sum(ky));
        exact=(-0.00016582623137774725+0.00230774838667365i)*cosh(q*(h+z))/cosh(q*h);
        % The isolated triad is at (+6,-1) in the FFT grid.
        phi=fft2(r.components.phi33);
        p=fft2(r.components.p33);
        factor=2*exp(1i*omega*t)/numel(phi);
        phi_err=abs(factor*phi(32,7)/exact-1);
        p_err=abs(factor*p(32,7)/(1i*omega*exact)-1);
        assert(max(phi_err,p_err)<5e-5);
        fprintf('Three-wave relative errors: phi33=%.8g, p33=%.8g\n',phi_err,p_err);
        if exist('csv','var') && ~isempty(csv)
            data=zeros(numel(phi),5);
            for j=1:numel(names)
                data(:,j)=reshape(r.(names{j}).',[],1);
            end
            writematrix(data,csv);
        end
    end
end
