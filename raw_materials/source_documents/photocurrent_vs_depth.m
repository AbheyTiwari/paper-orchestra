%% Provisional reproduction of Figure 2: Wagner et al. (1993)
% My reasoning:
% 1) Figure 2 plots photocurrent density against layer thickness, not n(x).
% 2) I use the paper's steady-state diffusion equation:
%       -D*d2n/dx2 = G(x) - n/tau0, with n(0)=n(d)=0.
% 3) Since L_D^2 = D*tau0, the boundary-flux weighting can be written
%    using L_D alone. I integrate the generated excitons over depth and
%    wavelength to obtain the interface exciton flux and photocurrent.
% 4) I convert AM1.5 spectral irradiance to photon flux, then scale the
%    total reference spectrum from about 1000 to 950 W/m^2, as stated
%    in the paper (95 mW/cm^2).
% 5) I keep the original digitized points as source data and interpolate
%    only to evaluate alpha at AM1.5 wavelengths.
%
% IMPORTANT LIMITATIONS:
% - Values outside each digitized wavelength range are set to alpha = 0;
%   this is a numerical boundary choice, not evidence of zero absorption.
% - The fixed 28 nm CuPc filter in panel (b) is an assumption and must be
%   checked against the exact setup used for Figure 2(b).
% - Digitized spectra and reconstructed curves remain provisional.
%
% Units:
% alpha: cm^-1; x,d,L_D: cm; photon flux: photons cm^-2 s^-1 nm^-1.
% Result: mA/cm^2.



%% Load data (the digitized CSV files have no header row)
CuPc = readmatrix('CuPc.csv');
MPP  = readmatrix('M-PP.csv');
AM15 = readtable('am15g.csv');

CuPc = CuPc(all(isfinite(CuPc),2),:);
MPP  = MPP(all(isfinite(MPP),2),:);

% Each absorption CSV is expected to contain:
% column 1 = wavelength in nm; column 2 = alpha in units of 10^5 cm^-1.
assert(size(CuPc,2) >= 2 && size(MPP,2) >= 2, ...
    'Absorption CSVs must contain wavelength and alpha columns.');
CuPc = cleanDigitized(CuPc(:,1:2));
MPP  = cleanDigitized(MPP(:,1:2));

% Restrict AM1.5 to the spectral range used by the paper's absorption plot.
keep = AM15.lam_nm >= 350 & AM15.lam_nm <= 850;
lambda_nm = AM15.lam_nm(keep);
E_W_m2_nm = AM15.am15g_W_m2_nm(keep);

% The reference AM1.5 dataset integrates to approximately 1000 W/m^2.
% The paper states 95 mW/cm^2 = 950 W/m^2, so scale irradiance by 0.95.
E_W_m2_nm = 0.95 .* E_W_m2_nm;

% Photon flux = spectral irradiance * photon wavelength / (h*c).
h = 6.62607015e-34;       % J*s
c0 = 299792458;           % m/s
q = 1.602176634e-19;      % C
phi_cm2_s_nm = E_W_m2_nm .* (lambda_nm*1e-9) ./ (h*c0) ./ 1e4;

% Figure 1 vertical axis is labelled in units of 10^5 cm^-1.
alphaCu = makeAlpha(CuPc, lambda_nm, 'pchip');
alphaMP = makeAlpha(MPP,  lambda_nm, 'linear');

% Report the actual ranges used, so truncation is visible rather than hidden.
fprintf('CuPc digitized wavelength range: %.1f to %.1f nm\n', ...
    min(CuPc(:,1)), max(CuPc(:,1)));
fprintf('M-PP digitized wavelength range: %.1f to %.1f nm\n', ...
    min(MPP(:,1)), max(MPP(:,1)));

% Visual data sanity check before calculating current.
figure('Color','w');
plot(CuPc(:,1), CuPc(:,2), 'LineWidth', 1.5); hold on;
plot(MPP(:,1), MPP(:,2), 'LineWidth', 1.5);
xlabel('Wavelength (nm)');
ylabel('\alpha (10^5 cm^{-1})');
legend('CuPc','M-PP','Location','best');
title('Digitized absorption spectra: input check');
grid on; box on;

%% Thickness and diffusion-length values used in paper's Figure 2
thickness_nm = (1:300)';
LD_nm = [5 10 15 20];

% The Figure 2 caption does not specify the fixed first-layer thickness.
% I use 28 nm CuPc as a stated modelling assumption, based on the paper's
% later optimized CuPc/M-PP design. Change this if the original setup differs.
d1_nm = 28;
phiAfterCu = phi_cm2_s_nm .* exp(-alphaCu .* (d1_nm*1e-7));

jCuPc = zeros(numel(thickness_nm),numel(LD_nm));
jMPP  = zeros(numel(thickness_nm),numel(LD_nm));

for k = 1:numel(LD_nm)
    LD = LD_nm(k);
    for ii = 1:numel(thickness_nm)
        d = thickness_nm(ii);

        % Layer 1: illumination enters at x=0; dissociation interface at x=d.
        % Boundary flux weighting from the Green-function solution:
        % sinh(x/L_D)/sinh(d/L_D).
        jCuPc(ii,k) = interfaceCurrent(alphaCu, phi_cm2_s_nm, ...
            lambda_nm, d, LD, 'back', q);

        % Layer 2: light is filtered by the first CuPc layer; dissociation
        % occurs at x=0, so weighting is sinh((d-x)/L_D)/sinh(d/L_D).
        jMPP(ii,k) = interfaceCurrent(alphaMP, phiAfterCu, ...
            lambda_nm, d, LD, 'front', q);
    end
end

%% Plot Figure 2(a) and 2(b)
% The paper's thickness axis is logarithmic, so use semilogx rather than plot.
figure('Color','w');
tiledlayout(2,1);

nexttile;
semilogx(thickness_nm,jCuPc,'LineWidth',1.7);
xlabel('Layer thickness (nm)');
ylabel('Photocurrent density (mA/cm^2)');
title('(a) CuPc as first layer: flux at back interface');
legend('L_D = 5 nm','L_D = 10 nm','L_D = 15 nm','L_D = 20 nm', ...
    'Location','best');
set(gca,'XScale','log','XTick',[1 3 10 30 100 300], ...
    'XLim',[1 300]);
grid on; box on;

nexttile;
semilogx(thickness_nm,jMPP,'LineWidth',1.7);
xlabel('Layer thickness (nm)');
ylabel('Photocurrent density (mA/cm^2)');
title(sprintf('(b) M-PP as second layer; fixed CuPc filtering thickness = %.0f nm',d1_nm));
legend('L_D = 5 nm','L_D = 10 nm','L_D = 15 nm','L_D = 20 nm', ...
    'Location','best');
set(gca,'XScale','log','XTick',[1 3 10 30 100 300], ...
    'XLim',[1 300]);
grid on; box on;

%% Export numerical curves
results = table(thickness_nm,'VariableNames',{'thickness_nm'});
for k = 1:numel(LD_nm)
    results.(sprintf('CuPc_LD%d_mA_cm2',LD_nm(k))) = jCuPc(:,k);
    results.(sprintf('MPP_LD%d_mA_cm2',LD_nm(k))) = jMPP(:,k);
end
writetable(results,'figure2_curves_provisional.csv');

fprintf('Saved figure2_curves_provisional.csv\n');
fprintf(['WARNING: results remain provisional. Values outside each digitized ' ...
    'spectrum are set to alpha = 0.\n']);

%% Local functions
function dataOut = cleanDigitized(dataIn)
    dataIn = sortrows(dataIn,1);
    xr = round(dataIn(:,1),1);
    [~,~,g] = unique(xr);
    x = accumarray(g,dataIn(:,1),[],@mean);
    y = accumarray(g,dataIn(:,2),[],@mean);
    y = max(y,0); % negative tail values are digitization/baseline artifacts
    dataOut = sortrows([x y],1);
end

function alpha = makeAlpha(data,lambda_nm,method)
    x = data(:,1);
    y = data(:,2) .* 1e5; % graph axis scale: 10^5 cm^-1
    if strcmpi(method,'pchip')
        alpha = interp1(x,y,lambda_nm,'pchip',NaN);
    else
        alpha = interp1(x,y,lambda_nm,'linear',NaN);
    end
    % Do not extrapolate outside measured/digitized wavelength range.
    alpha(~isfinite(alpha)) = 0;
    alpha = max(alpha,0);
end

function j_mA_cm2 = interfaceCurrent(alpha,phi,lambda_nm,d_nm,LD_nm,side,q)
    d_cm = d_nm*1e-7;
    LD_cm = LD_nm*1e-7;
    % Depth grid spacing is at most 0.5 nm.
    Nx = max(201,ceil(2*d_nm)+1);
    x_cm = linspace(0,d_cm,Nx);

    if strcmpi(side,'back')
        weight = sinh(x_cm/LD_cm) ./ sinh(d_cm/LD_cm);
    else
        weight = sinh((d_cm-x_cm)/LD_cm) ./ sinh(d_cm/LD_cm);
    end

    % Spectral generation rate G(lambda,x) = alpha*phi*exp(-alpha*x).
    G = (alpha(:).*phi(:)) .* exp(-alpha(:).*x_cm);
    fluxPerNm = trapz(x_cm,G.*weight,2); % photons cm^-2 s^-1 nm^-1
    photonFlux = trapz(lambda_nm,fluxPerNm); % photons cm^-2 s^-1
    j_mA_cm2 = q*photonFlux*1000;
end
