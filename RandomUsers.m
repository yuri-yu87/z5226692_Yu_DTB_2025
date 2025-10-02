% Monte Carlo Simulation - randomly deploy users
% over Rayleigh fading + AWGN and Rician Fading + AWGN
clc; clear; close all;

%% ==== System Parameters ====

C = 1.2;               % Target rate (bps/Hz)
SNR_dB = 0:1:15;       % SNR in dB
SNR = 10.^(SNR_dB/10); % Linear scale
N0 = 1;                % Noise power
N = 1e6;               % Number of Monte Carlo samples
gamma_th = 2^C - 1;    % Outage threshold
% users deployment para
R = 3;                 % Deployment radius (m)
alpha = 2.2;           % Path loss exponent
% Rician fading para
hd = 1;                % LoS component
K = 5;                 % Rician K-factor
E_hs2 = 1;             % Scattered components

% Modulation
bits = randi([0, 1], N, 1);
txSignal = 2 * bits - 1;

%% ==== Rayleigh Fading with AWGN ====

% Analytical BER + outage probability

Pb_Ray_AWGN = 0.5 * (1 - sqrt(SNR ./ (1 + SNR)));
Po_Ray = 1 - exp(-gamma_th ./ SNR);

% Simulated BER + outage probability

Pb_Ray_sim = zeros(size(SNR));
Po_Ray_sim = zeros(size(SNR));

for i = 1:length(SNR)
    gamma_b = SNR(i);  % Average SNR

    % bits = randi([0, 1], N, 1);
    % txSignal = 2 * bits - 1;
    h = sqrt(0.5)*(randn(N,1) + 1i*randn(N,1));
    h_abs = abs(h);
    h_abs2 = abs(h).^2;

    noise_std = sqrt(1/(2*gamma_b));
    noise = noise_std * (randn(N,1) + 1i*randn(N,1)); % Complex Guassian Noise
    % noise = sqrt(1 ./ (2 * gamma_b)) .* randn(N, 1);

    rxSignal = h_abs .* txSignal + noise;
    rxSignal = rxSignal ./ h_abs;  % Equalization
    rxBits = rxSignal > 0;
    Pb_Ray_sim(i) = mean(rxBits ~= bits);

    capacity = log2(1 + gamma_b * h_abs2);
    Po_Ray_sim(i) = mean(capacity < C);  % Outage probability  
end

%% ==== Rician Fading with AWGN ====

% Analytical BER + outage probability

Pb_Rician_AWGN = zeros(size(SNR));
for i = 1:length(SNR)
    gamma_b = SNR(i);
    faR = @(x) (K+1)/gamma_b * exp(-((K+1)/gamma_b)*x - K) .* ...
        besseli(0, 2*sqrt(K*(K+1)*x/gamma_b)); % PDF
    Pb_Rician_AWGN(i) = integral(@(x) 0.5 * erfc(sqrt(x)) .* faR(x), 0, 100); % 0, Inf
end

x_vals = linspace(0, 200, 1000);
figure;
plot(x_vals, faR(x_vals)) ;
grid On;

Po_Rician = zeros(size(SNR));
for i = 1:length(SNR)
    gamma_b = SNR(i);
    Po_Rician(i) = 1 - marcumq(sqrt(2*K), sqrt(2*(K+1)*gamma_th/gamma_b));
end

% Simulated BER + outage probability

Pb_Rician_sim = zeros(size(SNR));
Po_Rician_sim = zeros(size(SNR));

for i = 1:length(SNR)
    gamma_b = SNR(i);  % Average SNR
    % bits = randi([0, 1], N, 1);
    % txSignal = 2 * bits - 1;

    hs = sqrt(0.5) * (randn(N,1) + 1i*randn(N,1));
    h = sqrt(K/(K+1)) * hd + sqrt(1/(K+1)) * hs;
    h_abs = abs(h);

    noise_std = sqrt(1/(2*gamma_b));
    noise = noise_std * (randn(N,1) + 1i*randn(N,1)); % Complex Guassian Noise
    % noise = sqrt(1 ./ (2 * SNR)) .* randn(N, 1);

    rxSignal = h_abs .* txSignal + noise;

    rxSignal = rxSignal ./ h_abs;  % Equalization
    rxBits = rxSignal > 0;

    Pb_Rician_sim(i) = mean(rxBits ~= bits);

    h_abs2 = abs(h).^2;
    capacity = log2(1 + gamma_b * h_abs2);
    Po_Rician_sim(i) = mean(capacity < C);
end



%% ==== Randomly deploy users over Rayleigh Fading with AWGN ====
% Analytical BER + outage probability
A = (alpha + 2)/alpha;
G = gamma(A); 

Pb_Ray_AWGN_u = zeros(size(SNR));

for i = 1:length(SNR)
    gamma_i = SNR(i);
    k = 2 * (gamma_i)^(2/alpha) / (alpha * R^2);
    integrand = @(x) 0.5 * erfc(sqrt(x)) .* ...
        k ./ x.^A .* ...
        (G - gammainc((R^alpha) * x / gamma_i, A, 'upper') * G);
    Pb_Ray_AWGN_u(i) = integral(integrand, 0, Inf);
end

Po_Ray_u = zeros(size(SNR));
for i = 1:length(SNR)
    gamma_i = SNR(i);
    k = 2 * (gamma_i)^(2/alpha) / (alpha * R^2);
    integrand = @(x) ...
        k ./ x.^A .* ...
        (G - gammainc((R^alpha) * x / gamma_i, A, 'upper') * G);
    Po_Ray_u(i) = integral(integrand, 0, gamma_th);
end

% for i = 1:length(SNR)
%     gamma_b = SNR(i);
%     integrand = @(x) 0.5 * erfc(sqrt(x)) .* ...
%         (2 * gamma_b^(2/alpha) / (alpha * R^2)) .* ...
%         x.^(-(alpha+2)/alpha) .* ...
%         (gamma_inc(alpha+2/alpha, R^alpha*x/gamma_b));  % Under incomplete gamma function
%     Pb_Ray_AWGN_u(i) = integral(integrand, 0, Inf);
% end

% Po_Ray_u = zeros(size(SNR));
% for i = 1:length(SNR)
%     gamma_b = SNR(i);
%     integrand = @(x) ...
%         (2 * gamma_b^(2/alpha) / (alpha * R^2)) .* ...
%         x.^(-(alpha+2)/alpha) .* ...
%         (gamma_inc(alpha+2/alpha, R^alpha*x/gamma_b));
%     Po_Ray_u(i) = integral(integrand, 0, gamma_th);
% end


% Simulated BER + outage probability

Pb_Ray_user_sim = zeros(size(SNR));
Po_Ray_user_sim = zeros(size(SNR));

for i = 1:length(SNR)
    gamma_b = SNR(i);  % Average SNR

    d = R * sqrt(rand(N,1));         % Random distance (PDF ∝ 2r/R²)
    pathLoss = d.^(-alpha);          % Path loss

    % bits = randi([0, 1], N, 1);
    % txSignal = 2 * bits - 1;

    h = sqrt(0.5) * (randn(N,1) + 1i*randn(N,1));
    h_abs = abs(h);
    totalGain = h_abs .* sqrt(pathLoss);

    noise_std = sqrt(1/(2*gamma_b));
    noise = noise_std * (randn(N,1) + 1i*randn(N,1)); % Complex Guassian Noise

    rxSignal = totalGain .* txSignal + noise;

    rxSignal = rxSignal ./ totalGain;  % Equalization
    rxBits = rxSignal > 0;

    Pb_Ray_user_sim(i) = mean(rxBits ~= bits);

    % Outage probability simulation
    inst_capacity = log2(1 + gamma_b * (h_abs.^2) .* pathLoss);
    Po_Ray_user_sim(i) = mean(inst_capacity < C);
end



%% ==== Randomly deploy users over Rician Fading with AWGN ====

% Analytical BER + outage probability
Pb_Rician_AWGN_u = zeros(size(SNR));
Po_Rician_u = zeros(size(SNR));

ymin = R^(-alpha);

for i = 1:length(SNR)
    gamma_i = SNR(i);
    kappa = (K + 1) / gamma_i;

    % f_aR(x): Rician fading SNR PDF
    f_aR = @(z) kappa * exp(-(kappa .* z + K)) .* besseli(0, 2 * sqrt(K * kappa .* z));

    % f_{d^(-alpha)}(y): Path loss PDF
    f_dinv = @(y) (2 / (alpha * R^2)) .* y.^(-A);  % for y ≥ R^{-alpha}

    % f_{aR/d^alpha}(x): marginal PDF of effective SNR
    f_eff = @(x, y) (1 ./ y) .* f_dinv(y) .* f_aR(x ./ y);

    % BER integrand: 1/2 * erfc(sqrt(x)) * f_eff(x)
    integrand = @(x, y) 0.5 * erfc(sqrt(x)) .* f_eff(x, y);

    Pb_Rician_AWGN_u(i) = integral2(integrand, 0, 100, ymin, Inf, ...
        'RelTol',1e-3, 'AbsTol',1e-10); % 0-Inf

    integrand_o = @(x, y) f_eff(x, y);

    Po_Rician_u(i) = integral2(integrand_o, 0, gamma_th, ymin, 100, ...
        'RelTol',1e-3, 'AbsTol',1e-10);
end

x_val = linspace(0, 30, 1000);
y_vals = linspace(0, 30, 1000);
[X, Y] = meshgrid(x_val, y_vals);
Z = integrand(X, Y);   % Element-wise evaluation on the grid

figure;
surf(X, Y, Z)
xlabel('x'); ylabel('y'); zlabel('integrand(x, y)')
title('Surface Plot of Integrand');
shading interp
colorbar
grid On;




% for i = 1:length(SNR)
%     gamma_b = SNR(i);
% 
%     % Define BER integrand
%     Pb_integrand = @(x, r) ...
%         (0.5 * erfc(sqrt(x))) .* ...
%         ((K+1)/gamma_b) .* exp(-((K+1)/gamma_b)*x - K) .* ...
%         besseli(0, 2*sqrt(K*(K+1)*x/gamma_b)) .* ...
%         (2 * r / R^2);  % PDF of user distance
% 
%     % Define outage integrand
%     Po_integrand = @(x, r) ...
%         ((K+1)/gamma_b) .* exp(-((K+1)/gamma_b)*x - K) .* ...
%         besseli(0, 2*sqrt(K*(K+1)*x/gamma_b)) .* ...
%         (2 * r / R^2);
% 
%     % Outer integral over distance r
%     r_vals = linspace(0, R, 20);  % Sample points for r in [0, R]
% 
%     Pb_r_integrand = @(r) arrayfun(@(rr) integral(@(x) Pb_integrand(x, rr), 0, Inf), r); % 0-Inf
%     Po_r_integrand = @(r) arrayfun(@(rr) integral(@(x) Po_integrand(x, rr), 0, gamma_th / (rr^(-alpha))), r);
% 
%     % Numerical integration over r
%     Pb_Rician_AWGN_u(i) = trapz(r_vals, Pb_r_integrand(r_vals));
%     Po_Rician_u(i) = trapz(r_vals, Po_r_integrand(r_vals));
% end

% Simulated BER + outage probability

Pb_Rician_user_sim = zeros(size(SNR));
Po_Rician_user_sim = zeros(size(SNR));

for i = 1:length(SNR)
    gamma_b = SNR(i);  % Average SNR

    d = R * sqrt(rand(N,1));         % Random distance (PDF ∝ 2r/R²)
    pathLoss = d.^(-alpha);          % Path loss

    % bits = randi([0, 1], N, 1);
    % txSignal = 2 * bits - 1;

    % Rician fading gain
    hs = sqrt(0.5) * (randn(N,1) + 1i*randn(N,1));  % Scattered component
    h = sqrt(K/(K+1)) * hd + sqrt(1/(K+1)) * hs;    % Rician fading
    h_abs = abs(h);
    totalGain = h_abs .* sqrt(pathLoss);

    % AWGN
    noise_std = sqrt(1/(2 * gamma_b));
    noise = noise_std * (randn(N,1) + 1i*randn(N,1));  % Complex AWGN

    % Received signal
    rxSignal = totalGain .* txSignal + noise;
    rxSignal = rxSignal ./ totalGain;  % Equalization

    rxBits = rxSignal > 0;
    Pb_Rician_user_sim(i) = mean(rxBits ~= bits);

    % Instantaneous capacity and outage
    inst_capacity = log2(1 + gamma_b * (abs(h).^2) .* pathLoss);
    Po_Rician_user_sim(i) = mean(inst_capacity < C);
end

%% Plot

% BER Plot
figure;
semilogy(SNR_dB, Pb_Ray_AWGN, 'b--', 'LineWidth', 2); hold on;
semilogy(SNR_dB, Pb_Ray_sim, 'o-', 'Color', 'b','MarkerEdgeColor', 'b', 'MarkerFaceColor', 'none', 'LineWidth', 0.5);
semilogy(SNR_dB, Pb_Rician_AWGN, 'r--', 'LineWidth', 2);
semilogy(SNR_dB, Pb_Rician_sim, 'o-', 'Color', 'r','MarkerEdgeColor', 'r', 'MarkerFaceColor', 'none', 'LineWidth', 0.5);
semilogy(SNR_dB, Pb_Ray_AWGN_u, 'c--', 'LineWidth', 2);
semilogy(SNR_dB, Pb_Ray_user_sim, 'o-', 'Color', 'c','MarkerEdgeColor', 'c', 'MarkerFaceColor', 'none', 'LineWidth', 0.5);
semilogy(SNR_dB, Pb_Rician_AWGN_u, 'm--', 'LineWidth', 2);
semilogy(SNR_dB, Pb_Rician_user_sim, 'o-', 'Color', 'm','MarkerEdgeColor', 'm', 'MarkerFaceColor', 'none', 'LineWidth', 0.5);
xlabel('SNR (dB)');
ylabel('Bit Error Rate (BER)');
title('BER vs SNR');
legend('Analytical Rayleigh', 'Simulated Rayleigh', ...
       'Analytical Rician', 'Simulated Rician', ...
       'Analytical Rayleigh (Random Users)', 'Simulated Rayleigh (Random Users)', ...
       'Analytical Rician (Random Users)', 'Simulated Rician (Random Users)', ...
       'Location', 'southwest');
grid on;

% Outage Probability Plot
figure;
semilogy(SNR_dB, Po_Ray, 'b--', 'LineWidth', 2); hold on;
semilogy(SNR_dB, Po_Ray_sim, 'o-', 'Color', 'b','MarkerEdgeColor', 'b', 'MarkerFaceColor', 'none', 'LineWidth', 0.5);
semilogy(SNR_dB, Po_Rician, 'r--', 'LineWidth', 2);
semilogy(SNR_dB, Po_Rician_sim, 'o-', 'Color', 'r','MarkerEdgeColor', 'r', 'MarkerFaceColor', 'none', 'LineWidth', 0.5);
semilogy(SNR_dB, Po_Ray_u, 'c--', 'LineWidth', 2);
semilogy(SNR_dB, Po_Ray_user_sim, 'o-', 'Color', 'c','MarkerEdgeColor', 'c', 'MarkerFaceColor', 'none', 'LineWidth', 0.5);
semilogy(SNR_dB, Po_Rician_u, 'm--', 'LineWidth', 2);
semilogy(SNR_dB, Po_Rician_user_sim, 'o-', 'Color', 'm','MarkerEdgeColor', 'm', 'MarkerFaceColor', 'none', 'LineWidth', 0.5);
xlabel('SNR (dB)');
ylabel('Outage Probability');
title('Outage Probability vs SNR');
legend('Analytical Rayleigh', 'Simulated Rayleigh', ...
       'Analytical Rician', 'Simulated Rician', ...
       'Analytical Rayleigh (Random Users)', 'Simulated Rayleigh (Random Users)', ...
       'Analytical Rician (Random Users)', 'Simulated Rician (Random Users)', ...
       'Location', 'southwest');
grid on;


%% ==== Functions ====

function g = gamma_inc(s, x)
    g = gamma(s) - gammainc(x, s, 'upper') * gamma(s);  % Under incomplete gamma function
end








