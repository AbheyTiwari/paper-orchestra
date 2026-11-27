%% NUMERICAL VALIDATION: ANALYTICAL SOLUTION VS RK4
% Uses existing AM1.5G spectrum and digitized CuPc/M-PP absorption data.
%
% Governing equation:
%   D_ex*n''(x) - n(x)/tau_ex + G(x) = 0
%
% Boundary conditions:
%   n(0) = 0, n(d) = 0
%
% Diffusion length:
%   L_D = sqrt(D_ex*tau_ex)
%
% Because D_ex and tau_ex are not individually available, define:
%   u(x) = D_ex*n(x)
%
% Then:
%   u''(x) - u(x)/L_D^2 = -G(x)
%
% The normalized u(x) profile is identical to normalized n(x).
% Absolute exciton density requires D_ex or tau_ex independently.
%
% MODEL ASSUMPTIONS:
%   L_D = 10 nm
%   CuPc thickness = 28 nm
%   M-PP thickness = 35 nm
%   Total incident power = 950 W/m^2
%   Exciton generation yield = 1
%   Interface dissociation yield = 1
%
% The 28 nm CuPc optical filter used for the M-PP calculation is an
% explicit modelling assumption, not a measured device parameter.

%% 1. LOAD EXISTING CSV FILES

assert(isfile('am15g.csv') && ...
       isfile('CuPc.csv') && ...
       isfile('M-PP.csv'), ...
    ['Required files not found. Place am15g.csv, CuPc.csv and ' ...
     'M-PP.csv in the MATLAB Current Folder.']);

AM15 = readtable('am15g.csv');

requiredColumns = {'lam_nm','am15g_W_m2_nm'};

assert(all(ismember(requiredColumns, ...
       AM15.Properties.VariableNames)), ...
    'am15g.csv must contain lam_nm and am15g_W_m2_nm.');

CuPc = cleanDigitized(readmatrix('CuPc.csv'));
MPP  = cleanDigitized(readmatrix('M-PP.csv'));

%% 2. PREPARE THE AM1.5G SOLAR SPECTRUM

spectrum = [AM15.lam_nm, AM15.am15g_W_m2_nm];

spectrum = spectrum(all(isfinite(spectrum),2),:);
spectrum = sortrows(spectrum,1);

lambdaAll = spectrum(:,1).';
EAll = spectrum(:,2).';

% Scale total incident irradiance to 95 mW/cm^2 = 950 W/m^2.

Ptotal = trapz(lambdaAll,EAll);

assert(isfinite(Ptotal) && Ptotal > 0, ...
    'Invalid AM1.5G spectrum.');

EAll = EAll .* (950/Ptotal);

% Restrict the calculation to the wavelength range of the
% digitized absorption spectra.

keep = lambdaAll >= 350 & lambdaAll <= 850;

lambda_nm = lambdaAll(keep);
E_W_m2_nm = EAll(keep);

% Convert irradiance to photon flux:
% photons / (cm^2 s nm)

hPlanck = 6.62607015e-34;   % Planck constant [J s]
cLight  = 299792458;       % Speed of light [m/s]
q       = 1.602176634e-19; % Elementary charge [C]

phi0 = E_W_m2_nm .* (lambda_nm*1e-9) ...
       ./ (hPlanck*cLight) ./ 1e4;

%% 3. INTERPOLATE ABSORPTION COEFFICIENTS

% Digitized CSV absorption values are in units of 10^5 cm^-1.

alphaCu = makeAlpha(CuPc,lambda_nm,'pchip');
alphaMP = makeAlpha(MPP,lambda_nm,'linear');

%% 4. MODEL SETTINGS

% These are model settings, not fitted experimental values.

LD_nm = 10;
LD_cm = LD_nm*1e-7;

dCu_nm = 28;
dMP_nm = 35;

dCu_cm = dCu_nm*1e-7;
dMP_cm = dMP_nm*1e-7;

eta_g = 1.0;
eta_d = 1.0;

% Odd number of points places the RK4 midpoint exactly on the grid.

Nplot = 1001;

%% 5. CU-Pc: ANALYTICAL AND NUMERICAL PROFILES

xCu = linspace(0,dCu_cm,Nplot).';

% Spectrally integrated generation rate:
%
% G(x) = integral alpha(lambda)*phi(lambda) ...
%                   * exp(-alpha(lambda)*x) d(lambda)

GCu = @(x) trapz(lambda_nm, ...
    eta_g .* alphaCu .* phi0 .* exp(-alphaCu.*x));

% Analytical closed-form solution, integrated across wavelength.

[uCuA,duCuA] = analyticalSpectral( ...
    xCu,lambda_nm,alphaCu,phi0, ...
    LD_cm,dCu_cm,eta_g);

% Independent numerical solution using RK4 shooting.

[uCuR,duCuR] = rk4Dirichlet(xCu,LD_cm,GCu);

%% 6. M-PP: ANALYTICAL AND NUMERICAL PROFILES

xMP = linspace(0,dMP_cm,Nplot).';

% Light transmitted through the first CuPc layer.

phiAfterCu = phi0 .* exp(-alphaCu*dCu_cm);

% Generation in M-PP after optical filtering by CuPc.

GMP = @(x) trapz(lambda_nm, ...
    eta_g .* alphaMP .* phiAfterCu .* exp(-alphaMP.*x));

[uMPA,duMPA] = analyticalSpectral( ...
    xMP,lambda_nm,alphaMP,phiAfterCu, ...
    LD_cm,dMP_cm,eta_g);

[uMPR,duMPR] = rk4Dirichlet(xMP,LD_cm,GMP);

%% 7. NUMERICAL ERROR AND BOUNDARY CHECKS

% Normalize each error by its analytical profile maximum.

scaleCu = max(abs(uCuA));
scaleMP = max(abs(uMPA));

assert(scaleCu > 0 && scaleMP > 0, ...
    'A calculated profile is zero. Check the input data.');

errCu = max(abs(uCuR-uCuA))/scaleCu;
errMP = max(abs(uMPR-uMPA))/scaleMP;

% Normalized boundary residuals.

bcCuA = max(abs([uCuA(1),uCuA(end)]))/scaleCu;
bcCuR = max(abs([uCuR(1),uCuR(end)]))/max(abs(uCuR));

bcMPA = max(abs([uMPA(1),uMPA(end)]))/scaleMP;
bcMPR = max(abs([uMPR(1),uMPR(end)]))/max(abs(uMPR));

fprintf('\nNUMERICAL VALIDATION\n');
fprintf('Diffusion length: %.2f nm\n',LD_nm);

fprintf('\nMaximum normalized profile error:\n');
fprintf('CuPc: %.6e\n',errCu);
fprintf('M-PP: %.6e\n',errMP);

fprintf('\nNormalized boundary residuals:\n');
fprintf('CuPc analytical: %.6e\n',bcCuA);
fprintf('CuPc RK4:        %.6e\n',bcCuR);
fprintf('M-PP analytical: %.6e\n',bcMPA);
fprintf('M-PP RK4:        %.6e\n',bcMPR);

%% 8. GRID-CONVERGENCE CHECK

% Evaluate RK4 against the analytical solution on progressively
% finer grids. Errors should decrease as the grid is refined.

Ntest = [51 101 201 401 801];

convCu = zeros(size(Ntest));
convMP = zeros(size(Ntest));

for k = 1:numel(Ntest)

    xtCu = linspace(0,dCu_cm,Ntest(k)).';

    [uAtCu,~] = analyticalSpectral( ...
        xtCu,lambda_nm,alphaCu,phi0, ...
        LD_cm,dCu_cm,eta_g);

    [uRtCu,~] = rk4Dirichlet(xtCu,LD_cm,GCu);

    convCu(k) = max(abs(uRtCu-uAtCu)) ...
                / max(abs(uAtCu));

    xtMP = linspace(0,dMP_cm,Ntest(k)).';

    [uAtMP,~] = analyticalSpectral( ...
        xtMP,lambda_nm,alphaMP,phiAfterCu, ...
        LD_cm,dMP_cm,eta_g);

    [uRtMP,~] = rk4Dirichlet(xtMP,LD_cm,GMP);

    convMP(k) = max(abs(uRtMP-uAtMP)) ...
                / max(abs(uAtMP));

end

fprintf('\nGRID CONVERGENCE\n');
fprintf('Points       CuPc error       M-PP error\n');

for k = 1:numel(Ntest)
    fprintf('%5d       %.6e       %.6e\n', ...
        Ntest(k),convCu(k),convMP(k));
end

%% 9. ONE STANDARD MATLAB FIGURE

% Analytical curves = solid lines.
% RK4 solutions = discrete markers.
%
% The curves should nearly overlap when the numerical method is accurate.
% Error is quantified independently in the Command Window.

figure('Color','w');

% CuPc analytical solution.

plot(xCu*1e7,uCuA/scaleCu,'-', ...
    'Color',[0 0.4470 0.7410], ...
    'LineWidth',1.8, ...
    'DisplayName','CuPc analytical');

hold on;

% CuPc RK4 solution.

stepCu = max(1,round(numel(xCu)/32));

plot(xCu(1:stepCu:end)*1e7, ...
     uCuR(1:stepCu:end)/scaleCu,'o', ...
    'Color',[0 0.4470 0.7410], ...
    'MarkerSize',4, ...
    'LineStyle','none', ...
    'DisplayName','CuPc RK4');

% M-PP analytical solution.

plot(xMP*1e7,uMPA/scaleMP,'-', ...
    'Color',[0.8500 0.3250 0.0980], ...
    'LineWidth',1.8, ...
    'DisplayName','M-PP analytical');

% M-PP RK4 solution.

stepMP = max(1,round(numel(xMP)/32));

plot(xMP(1:stepMP:end)*1e7, ...
     uMPR(1:stepMP:end)/scaleMP,'s', ...
    'Color',[0.8500 0.3250 0.0980], ...
    'MarkerSize',4, ...
    'LineStyle','none', ...
    'DisplayName','M-PP RK4');

xlabel('Depth, x (nm)');
ylabel('Normalized exciton-density profile');

title(sprintf( ...
    'Analytical vs. RK4 Solutions (L_D = %.1f nm)',LD_nm));

legend('Location','best');
grid on;
box on;

xlim([0 max(dCu_nm,dMP_nm)]);

set(gca,'FontName','Arial', ...
        'FontSize',10, ...
        'Layer','top');

hold off;

%% ============================================================
% LOCAL FUNCTIONS
%% ============================================================

function dataOut = cleanDigitized(dataIn)

    % Remove invalid rows and retain wavelength and absorption columns.

    dataIn = dataIn(:,1:2);
    dataIn = dataIn(all(isfinite(dataIn),2),:);
    dataIn = sortrows(dataIn,1);

    % Merge duplicate wavelength points.

    xr = round(dataIn(:,1),1);
    [~,~,g] = unique(xr);

    x = accumarray(g,dataIn(:,1),[],@mean);
    y = accumarray(g,dataIn(:,2),[],@mean);

    % Remove negative digitization artifacts.

    y = max(y,0);

    dataOut = sortrows([x y],1);

end

function alpha = makeAlpha(data,lambda_nm,method)

    % Convert digitized units of 10^5 cm^-1 to cm^-1.

    alpha = interp1( ...
        data(:,1),data(:,2)*1e5, ...
        lambda_nm,method,NaN);

    % Do not extrapolate outside the digitized wavelength range.

    alpha(~isfinite(alpha)) = 0;
    alpha = max(alpha,0);

end

function [u,du] = analyticalSpectral( ...
    x,lambda_nm,alpha,phi,LD,d,eta_g)

    % Analytical solution for u = D_ex*n, integrated over wavelengths.
    %
    % ODE at each wavelength:
    %   u'' - beta^2*u = -amp*exp(-alpha*x)
    %
    % beta = 1/LD
    % amp  = eta_g*alpha*phi
    %
    % Boundary conditions:
    %   u(0) = u(d) = 0

    x = x(:);

    lambda_nm = lambda_nm(:).';
    alpha = alpha(:).';
    phi = phi(:).';

    beta = 1/LD;

    Nx = numel(x);
    Nlam = numel(lambda_nm);

    U = zeros(Nx,Nlam);
    dU = zeros(Nx,Nlam);

    % Homogeneous correction functions that enforce the boundaries.

    H0 = sinh(beta*(d-x))/sinh(beta*d);
    Hd = sinh(beta*x)/sinh(beta*d);

    for j = 1:Nlam

        a = alpha(j);
        amp = eta_g*a*phi(j);

        if amp == 0
            continue;
        end

        % Resonant case: alpha = beta.
        % The usual exponential particular solution is invalid here.

        if abs(a-beta) <= 1e-8*max(abs(a),beta)

            K = amp/(2*beta);

            p = K*x.*exp(-beta*x);
            dp = K*exp(-beta*x).*(1-beta*x);

            pd = K*d*exp(-beta*d);

            U(:,j) = p-pd*Hd;

            dU(:,j) = dp ...
                - pd*beta*cosh(beta*x)/sinh(beta*d);

        else

            % Non-resonant particular solution:
            % u_p = C*exp(-alpha*x)

            C = amp/(beta^2-a^2);

            ea = exp(-a*x);
            ed = exp(-a*d);

            % Add homogeneous terms to satisfy both boundaries.

            U(:,j) = C*(ea-H0-ed*Hd);

            dU(:,j) = C*( ...
                -a*ea ...
                + beta*cosh(beta*(d-x))/sinh(beta*d) ...
                - ed*beta*cosh(beta*x)/sinh(beta*d));

        end

    end

    % Integrate each wavelength contribution across the spectrum.

    u = trapz(lambda_nm,U,2);
    du = trapz(lambda_nm,dU,2);

end

function [u,du] = rk4Dirichlet(x,LD,Gfun)

    % Independent fourth-order Runge-Kutta shooting method.
    %
    % Solve two initial-value problems:
    %
    % 1. Source-driven:
    %    u(0)=0, u'(0)=0, with generation G(x).
    %
    % 2. Homogeneous:
    %    u(0)=0, u'(0)=1, with no generation.
    %
    % By linearity:
    %    u(x) = u_source(x) + s*u_homogeneous(x)
    %
    % Choose s so that u(d)=0.

    Ysource = integrateRK4( ...
        x,LD,Gfun,[0;0],true);

    Yhom = integrateRK4( ...
        x,LD,Gfun,[0;1],false);

    if abs(Yhom(1,end)) < eps
        error('RK4 shooting denominator is numerically zero.');
    end

    slope0 = -Ysource(1,end)/Yhom(1,end);

    Y = Ysource+slope0*Yhom;

    u = Y(1,:).';
    du = Y(2,:).';

end

function Y = integrateRK4(x,LD,Gfun,y0,useSource)

    % Classical fourth-order Runge-Kutta integrator.
    %
    % State vector:
    %   y(1) = u
    %   y(2) = du/dx
    %
    % First-order system:
    %   u'  = y(2)
    %   u'' = u/LD^2 - G(x)

    x = x(:);

    N = numel(x);
    dx = x(2)-x(1);

    if max(abs(diff(x)-dx)) > 1e-10*abs(dx)
        error('RK4 grid must be uniformly spaced.');
    end

    Y = zeros(2,N);
    Y(:,1) = y0;

    for k = 1:N-1

        xk = x(k);
        yk = Y(:,k);

        k1 = rhs(xk,yk,LD,Gfun,useSource);

        k2 = rhs(xk+dx/2, ...
            yk+dx*k1/2,LD,Gfun,useSource);

        k3 = rhs(xk+dx/2, ...
            yk+dx*k2/2,LD,Gfun,useSource);

        k4 = rhs(xk+dx, ...
            yk+dx*k3,LD,Gfun,useSource);

        Y(:,k+1) = yk+(dx/6)* ...
            (k1+2*k2+2*k3+k4);

    end

end

function dy = rhs(x,y,LD,Gfun,useSource)

    if useSource
        G = Gfun(x);
    else
        G = 0;
    end

    dy = [y(2);
          y(1)/(LD^2)-G];

end