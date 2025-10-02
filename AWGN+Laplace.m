
% Monte Carlo Simulation - AWGN + Laplace
% Rayleigh fading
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

%% ==== Laplacian Noise Channel ====
% Simulated CDF of Laplace
x = linspace(-5, 5, 100);
b = sqrt(N0 / 2);  % Laplacian scale parameter

samples = generate_laplacian(N, b);
[cdf_y, cdf_x] = ecdf(samples);

% Analytical PDF,CDF of Laplace
lapPDF_theo = (1/sqrt(2*N0)) * exp(-sqrt(2/N0) * abs(x));

lapCDF_theo = zeros(size(x));
for i = 1:length(x)
    if x(i) <= 0
        lapCDF_theo(i) = 0.5 * exp(sqrt(2/N0) * x(i));
    else
        lapCDF_theo(i) = 1 - 0.5 * exp(-sqrt(2/N0) * x(i));
    end
end


% PLOT
figure;
subplot(2,1,1);
edges = linspace(-5, 5, 1000);

% Simulated pdf
[f, ~] = ksdensity(samples, x);   % KDE Kernel density estimation
plot(x, f, 'b'); hold on;
% histogram(samples, edges, 'Normalization', 'pdf'); hold on; % Hisrogram density estimation


plot(x, lapPDF_theo, 'r--', 'LineWidth', 2);
title('Laplacian PDF: Simulated vs Analytical');
xlabel('x'); ylabel('PDF');
legend('Simulated', 'Analytical'); grid on;

subplot(2,1,2);

plot(cdf_x, cdf_y, 'b'); hold on;

plot(x, lapCDF_theo, 'r--', 'LineWidth', 2);
title('Laplacian CDF: Simulated vs Analytical');
xlabel('x'); ylabel('CDF');
legend('Simulated', 'Analytical'); grid on;
xlim([-5, 5]); 

%% ==== BER of AWGN + Laplace Noise ====

% Analytical BER
Pb_AWGN = 0.5 * erfc(sqrt(SNR)); 
Pb_Lap = 0.5 * exp(-sqrt(2*SNR));  % Laplacian BER

% Simulated BER
Pb_AWGN_sim = arrayfun(@(x) berAWGN(x, N), SNR);  
Pb_Lap_sim = arrayfun(@(x) berLaplacian(x, N), SNR);


% Plot
figure;
semilogy(SNR_dB, Pb_AWGN_sim, 'bo-', ...
         SNR_dB, Pb_AWGN, 'rx-', ...
         SNR_dB, Pb_Lap_sim, 'mo-', ...
         SNR_dB, Pb_Lap, 'kx-', 'LineWidth', 1.5);
legend('AWGN Simulated', 'AWGN Analytical', ...
       'Laplacian Simulated', 'Laplacian Analytical', ...
       'Location', 'southwest');
xlabel('SNR (dB)');
ylabel('BER');
title('BER vs SNR for AWGN and Laplacian Noise Channels');
grid on;

%% ==== Rayleigh Fading with AWGN ====

% Analytical BER + outage probability

Pb_Ray_AWGN = 0.5 * (1 - sqrt(SNR ./ (1 + SNR)));
Po_Ray = 1 - exp(-gamma_th ./ SNR);

% Simulated BER + outage probability

Pb_Ray_sim = zeros(size(SNR));
Po_Ray_sim = zeros(size(SNR));

bits = randi([0, 1], N, 1);
txSignal = 2 * bits - 1;

for i = 1:length(SNR)
    gamma_b = SNR(i);  % Average SNR

    % bits = randi([0, 1], N, 1);
    % txSignal = 2 * bits - 1;
    h = sqrt(0.5)*(randn(N,1) + 1i*randn(N,1));
    h_abs = abs(h);
    h_abs2 = abs(h).^2;

    noise_std = sqrt(1/(2*gamma_b));
    noise = noise_std * (randn(N,1) + 1i*randn(N,1)); % Complex Guassian Noise

    rxSignal = h_abs .* txSignal + noise;
    rxSignal = rxSignal ./ h_abs;  % Equalization
    rxBits = rxSignal > 0;
    Pb_Ray_sim(i) = mean(rxBits ~= bits);

    capacity = log2(1 + gamma_b * h_abs2);
    Po_Ray_sim(i) = mean(capacity < C);  % Outage probability  
end

% Plot
figure;
semilogy(SNR_dB, Pb_Ray_AWGN, 'r-', 'LineWidth', 2); hold on;
semilogy(SNR_dB, Pb_Ray_sim, 'b--', 'LineWidth', 2); hold on;
semilogy(SNR_dB, Po_Ray, 'r-', 'LineWidth', 2); hold on;
semilogy(SNR_dB, Po_Ray_sim, 'b--', 'LineWidth', 2);

xlabel('SNR (dB)');
ylabel('Bit Error Rate (BER) & Outage Probability');
title('Rayleigh Fading: BER and Po vs SNR');
legend('Analytical BER', 'Simulated BER', 'Analytical Po', 'Simulated Po', 'Location', 'southwest');
grid on;


%% ==== Functions ====

% Function to generate Laplace noise
function x = generate_laplacian(N, b)
    u = rand(N, 1) - 0.5;
    x = -b * sign(u) .* log(1 - 2*abs(u));  % inverse CDF
end

% BER for Laplacian Noise
function BER = berLaplacian(SNR, N)
    bits = randi([0, 1], N, 1);         % Random bits
    txSignal = 2 * bits - 1;           % BPSK mapping

    % Adjust noise power for target SNR:
    Es = 1;  % BPSK symbol energy = 1
    N0_eff = Es / SNR;
    b = sqrt(N0_eff / 2);  % Scale Laplace accordingly
    noise = generate_laplacian(N, b);  % Adjusted noise

    rxSignal = txSignal + noise;
    rxBits = rxSignal > 0;
    BER = mean(rxBits ~= bits);
end

% BER for AWGN Noise
function BER = berAWGN(SNR, N)
    bits = randi([0, 1], N, 1);
    txSignal = 2 * bits - 1;  % BPSK symbols: -1, +1

    noise_std = sqrt(1/(2*SNR));
    noise = noise_std * (randn(N,1) + 1i*randn(N,1)); % Complex Guassian Noise
    
    rxSignal = txSignal + noise;

    rxBits = rxSignal > 0;
    BER = mean(rxBits ~= bits);
end



