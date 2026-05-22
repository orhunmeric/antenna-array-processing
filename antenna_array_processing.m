clear;
close all;

% 1 - Initial Parameters
M = 8;
fc = 900e6;
c = 3e8;

lambda = c / fc;
d = lambda / 2;
theta1_deg = 0;
theta1 = deg2rad(theta1_deg);

fprintf('lambda = %.4f m, d = %.4f m \n', lambda, d);

% 2 - Conventional Beamforming Vector

Psi1 = 2*pi * (d/lambda) * sin(theta1);   % Spatial frequency

% Steering / beamforming vector (normalized by sqrt(M))
w = (1/sqrt(M)) * exp(1j * (0:M-1)' * Psi1);

fprintf('Max of |w| = %.4f  (should be 1 = sqrt(M)/sqrt(M))\n',abs(w' * (1/sqrt(M))*exp(1j*(0:M-1)'*Psi1)));

% 3 - Array Pattern via Matrix Product w^H * V
S = 3601;
theta = linspace(-pi/2, pi/2, S);   % Angle vector

% Build M x S steering matrix V (one column per angle)
V = zeros(M, S);
for i = 1:S
    Psi_i = 2*pi * (d/lambda) * sin(theta(i));
    V(:,i) = (1/sqrt(M)) * exp(1j * (0:M-1)' * Psi_i);
end

pattern = w' * V; % 1 x S complex pattern
AF = abs(pattern); % Array factor (magnitude)

% 4 - Plotting Array Factor vs Diric vs Polar

Psi_vec  = 2*pi*(d/lambda)*(sin(theta) - sin(theta1));
% diric(x,M) = sin(M*x/2) / (M*sin(x/2)), MATLAB normalizes differently
diric_ref = abs(diric(Psi_vec, M));   % already normalized to peak=1
% Scale diric to match AF peak (sqrt(M))
diric_ref_scaled = diric_ref * sqrt(M);

figure('Name','Exercise 1 - Steps 1-4');

% Linear plot
subplot(1,2,1);
plot(rad2deg(theta), AF, 'b', 'LineWidth', 1.5); hold on;
plot(rad2deg(theta), diric_ref_scaled, 'r--', 'LineWidth', 1.5);
xlabel('\theta (degrees)'); ylabel('|AF(\theta)|');
title(sprintf('Array Factor  M=%d, d/\\lambda=0.5, \\theta_1=%d°', M, theta1_deg));
legend('Computed AF','diric reference');
grid on;

% Polar plot (Lec12 slide 17 style)
subplot(1,2,2);
polarplot(theta, AF, 'b', 'LineWidth', 1.5);
title('Polar Plot - Conventional BF');
ax = gca; ax.ThetaZeroLocation = 'top'; ax.ThetaDir = 'clockwise';

% 5.1 - 2x2 Subplot: vary M (fixed d, theta1 = 0)

M_values = [2, 8, 20, 50];
figure('Name','Step 5a - Vary M');
for k = 1:4
    Mk = M_values(k);
    wk = (1/sqrt(Mk)) * exp(1j*(0:Mk-1)' * 0);  % theta1=0 => Psi1=0
    Vk = zeros(Mk, S);
    for i = 1:S
        Psi_i = 2*pi*(d/lambda)*sin(theta(i));
        Vk(:,i) = (1/sqrt(Mk)) * exp(1j*(0:Mk-1)'*Psi_i);
    end
    AFk = abs(wk' * Vk);
    fprintf('M=%2d: max(AF)=%.4f, sqrt(M)=%.4f\n', Mk, max(AFk), sqrt(Mk));

    subplot(2,2,k);
    polarplot(theta, AFk, 'LineWidth', 1.5);
    title(sprintf('M = %d', Mk));
    ax = gca; ax.ThetaZeroLocation = 'top'; ax.ThetaDir = 'clockwise';
end
sgtitle('Step 5a: Vary M (d/\lambda=0.5, \theta_1=0°)');

% Step 5b -  2x2 Subplot: vary d/lambda (fixed M = 8, theta1 = 0)
d_over_lambda = [0.25, 0.5, 1, 2];
figure('Name','Step 5b - Vary d/lambda');
for k = 1:4
    dk = d_over_lambda(k) * lambda;
    wk = (1/sqrt(M)) * ones(M,1);   % theta1=0 => Psi1=0, e^0=1
    Vk = zeros(M, S);
    for i = 1:S
        Psi_i = 2*pi*(dk/lambda)*sin(theta(i));
        Vk(:,i) = (1/sqrt(M)) * exp(1j*(0:M-1)'*Psi_i);
    end
    AFk = abs(wk' * Vk);

    % Theoretical maxima
    m_vals = 0:5;
    arg = sin(theta1) + m_vals*(lambda/dk);
    valid = abs(arg) <= 1;
    theta_max = rad2deg(asin(arg(valid)));
    fprintf('d/lambda=%.2f: maxima at theta = %s deg\n', ...
            d_over_lambda(k), mat2str(round(theta_max,1)));

    subplot(2,2,k);
    polarplot(theta, AFk, 'LineWidth', 1.5);
    title(sprintf('d/\\lambda = %.2f', d_over_lambda(k)));
    ax = gca; ax.ThetaZeroLocation = 'top'; ax.ThetaDir = 'clockwise';
end
sgtitle('Step 5b: Vary d/\lambda (M=8, \theta_1=0°)');

% 6 - Null Locations & optimal d/lambda

% Nulls at: theta_null = arcsin(sin(theta1) +/- m/(M) * lambda/d),
%           m=1,2,... m ~= M,2M,...
% For maximum directivity & no grating lobes:
%   last null before grating lobe => set m=1 null at 90 deg:
%   sin(90) = sin(theta1) + 1/M * lambda/d  => d/lambda = 1/(M*(1-sin(theta1)))
% With theta1=0: d/lambda = 1/M ... but grating lobe condition is d/lambda < 1
% Actually: grating lobe at sin(theta)=1 => sin(theta1)+lambda/d=1
%           => d/lambda = 1/(1-sin(theta1)) 
% Optimal: d/lambda = 0.5 for theta1=0 (well-known result)
fprintf('\n--- Step 6: Optimal d/lambda ---\n');
fprintf('For theta1=0, no grating lobes when d/lambda <= 0.5\n');
fprintf('d/lambda = 1/(1+|sin(theta1)|) in general\n');

% 7 - FNBW with M=8, d/lambda = 0.5, theta1 = 30 deg
fprintf('\n--- Step 7 ---\n');
M7      = 8;
dl7     = 0.5;           % d/lambda
theta1_7 = deg2rad(30);

% First nulls: m=1, sign +/-
% theta_null = arcsin(sin(theta1) +/- 1/M * 1/(d/lambda))
arg_p = sin(theta1_7) + 1/M7 * 1/dl7;  % = sin(30)+1/4 = 0.5+0.25
arg_n = sin(theta1_7) - 1/M7 * 1/dl7;  % = 0.5-0.25

fprintf('arg+ = %.4f, arg- = %.4f\n', arg_p, arg_n);

if abs(arg_p) <= 1
    t_null_p = rad2deg(asin(arg_p));
    fprintf('theta_null_+1 = %.2f deg\n', t_null_p);
else
    fprintf('theta_null_+1 outside visible region\n');
    t_null_p = NaN;
end
if abs(arg_n) <= 1
    t_null_n = rad2deg(asin(arg_n));
    fprintf('theta_null_-1 = %.2f deg\n', t_null_n);
else
    t_null_n = NaN;
end

FNBW = abs(t_null_p - t_null_n);
fprintf('FNBW = |%.2f - %.2f| = %.2f deg\n', t_null_p, t_null_n, FNBW);

% Now theta1=60 deg: find minimum M for theta_null_+1 < 90 deg
fprintf('\ntheta1=60 deg: find min M so theta_null_+1 < 90 deg\n');
theta1_60 = deg2rad(60);
for Mtest = 1:200
    arg_test = sin(theta1_60) + 1/Mtest * 1/dl7;
    if arg_test < 1   % arcsin is defined => null < 90 deg
        fprintf('Minimum M = %d  (arg=%.4f)\n', Mtest, arg_test);
        break;
    end
end

% 8 - 12 - MVDR Beamformer

fprintf('\n--- Steps 8-12: MVDR ---\n');

% Step 8-9: Parameters
M  = 8; d = lambda/2;
theta1 = 0;                          % UE DoA
theta_int_deg = [20, -40, 60, -75, 80];  % 5 interferers
theta_int = deg2rad(theta_int_deg);

% Step 10: Steering matrix A(theta) - M x 6 [UE, interferers]
all_doas = [theta1, theta_int];      % 1 x 6
A_mat = zeros(M, 6);
for k = 1:6
    Psi_k = 2*pi*(d/lambda)*sin(all_doas(k));
    A_mat(:,k) = (1/sqrt(M)) * exp(1j*(0:M-1)'*Psi_k);
end

sigma_n = 1e-5;
Ry = A_mat * A_mat' + sigma_n * eye(M);   % Spatial covariance

% Step 11: MVDR beamformer (slide 18 of Lec12)
a1 = A_mat(:,1);                    % Steering vector for UE
w_mvdr = (Ry \ a1) / (a1' * (Ry \ a1));

% Step 12: Compute and plot MVDR pattern
V_full = zeros(M, S);
for i = 1:S
    Psi_i = 2*pi*(d/lambda)*sin(theta(i));
    V_full(:,i) = (1/sqrt(M)) * exp(1j*(0:M-1)'*Psi_i);
end
pattern_mvdr = w_mvdr' * V_full;
AF_mvdr = abs(pattern_mvdr);

figure('Name','Steps 8-12: MVDR Beamformer');
polarplot(theta, AF_mvdr, 'b', 'LineWidth', 2); hold on;

% Dashed lines for interferers
max_AF = max(AF_mvdr);
for k = 1:length(theta_int)
    rho = linspace(0, max_AF, 50);
    ang = theta_int(k) * ones(1,50);
    polarplot(ang, rho, 'r--', 'LineWidth', 1.5);
end
title('MVDR Beamformer - 5 interferers (original)');
ax = gca; ax.ThetaZeroLocation = 'top'; ax.ThetaDir = 'clockwise';
legend('MVDR pattern','Interferer DoAs');

% 13 - Repeat with theta_{i=1} = 10 and theta_{i=1} = 5
for first_int_deg = [10, 5]
    theta_int_mod = deg2rad([first_int_deg, -40, 60, -75, 80]);
    all_doas_mod  = [theta1, theta_int_mod];
    A_mod = zeros(M, 6);
    for k = 1:6
        Psi_k = 2*pi*(d/lambda)*sin(all_doas_mod(k));
        A_mod(:,k) = (1/sqrt(M)) * exp(1j*(0:M-1)'*Psi_k);
    end
    Ry_mod   = A_mod * A_mod' + sigma_n * eye(M);
    w_mod    = (Ry_mod \ a1) / (a1' * (Ry_mod \ a1));
    AF_mod   = abs(w_mod' * V_full);

    figure('Name', sprintf('Step 13: 1st interferer at %d deg', first_int_deg));
    polarplot(theta, AF_mod, 'b', 'LineWidth', 2); hold on;
    for k = 1:length(theta_int_mod)
        rho = linspace(0, max(AF_mod), 50);
        polarplot(theta_int_mod(k)*ones(1,50), rho, 'r--', 'LineWidth',1.5);
    end
    title(sprintf('MVDR: 1st interferer at %d°', first_int_deg));
    ax = gca; ax.ThetaZeroLocation='top'; ax.ThetaDir='clockwise';
end

% 14 - 31 interferers, modified MVDR normalization
theta_int_31 = deg2rad(linspace(-90, 90, 31));
all_doas_31  = [theta1, theta_int_31];   % 1+31 = 32
A_31 = zeros(M, 32);
for k = 1:32
    Psi_k = 2*pi*(d/lambda)*sin(all_doas_31(k));
    A_31(:,k) = (1/sqrt(M)) * exp(1j*(0:M-1)'*Psi_k);
end
Ry_31 = A_31 * A_31' + sigma_n * eye(M);

% Modified MVDR: w = Ry^{-1} a(theta1) / ||Ry^{-1} a(theta1)||_2
Ry_inv_a = Ry_31 \ a1;
w_mvdr_mod = Ry_inv_a / norm(Ry_inv_a, 2);

AF_mvdr_mod  = abs(w_mvdr_mod' * V_full);

% Conventional BF for comparison
w_conv = a1;
AF_conv = abs(w_conv' * V_full);

figure('Name','Step 14 - Modified MVDR vs Conventional');
subplot(1,2,1);
polarplot(theta, AF_mvdr_mod, 'b', 'LineWidth', 2);
title('Modified MVDR (31 interferers)');
ax=gca; ax.ThetaZeroLocation='top'; ax.ThetaDir='clockwise';

subplot(1,2,2);
polarplot(theta, AF_conv, 'r', 'LineWidth', 2);
title('Conventional BF (same params)');
ax=gca; ax.ThetaZeroLocation='top'; ax.ThetaDir='clockwise';

sgtitle('Step 14: Modified MVDR spreads nulls everywhere → nearly omnidirectional');