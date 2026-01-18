clear; clc;

% --------------------------------------------------
% PHYSICAL PARAMETERS
% --------------------------------------------------
R = 30;                           % Ohms (within range)
L = 25e-9;                        % Henries (updated)
C = 2e-12;                        % Farads (updated)

% Derived parameters
omega0 = 1 / sqrt(L * C);         % Natural frequency (rad/s)
f0 = omega0 / (2 * pi);           % Natural frequency (Hz)
kappa_values = [0.2, 0.3, 0.4, 0.5];   % Coupling coefficients, M/sqrt(L_R*L_S) what is M?
x = 3;                            % PTX scaling factor
gamma = (1 / (x * abs(R))) * sqrt((x * L) / (C / x)); % Dimensionless gain/loss param

% Frequency range for plotting (Hz)
f_plot = linspace(0, 300e6, 3000);
omega_plot = 2 * pi * f_plot / f0;  % Normalized to omega0

% Small damping for resonance width (normalized)
delta = 0.001;

% Similarity transform matrix (S = I2 ⊗ zeta)
%zeta = [sqrt(x), 0; 0, 1];
%S = kron(eye(2), zeta);
%Sinv = inv(S);

% -----------------------------
% Begin Plotting
% -----------------------------
figure;
tiledlayout(length(kappa_values), 1);

for idx = 1:length(kappa_values)
    kappa = kappa_values(idx);
    R_dB = zeros(size(omega_plot));

    for j = 1:length(omega_plot)
        w = omega_plot(j);

        denom = (1 - kappa^2);

        % Corrected Liouvillian L (dimensionless)
        L_mat = [
            0, 0, 1, 0;
            0, 0, 0, 1;
           -1/denom,        kappa/(sqrt(x)*denom),    1/(gamma*denom),    kappa/(sqrt(x)*gamma*denom);
            kappa*sqrt(x)/denom, -1/denom, -kappa*sqrt(x)/(gamma*denom), -1/(gamma*denom)
        ];

        H = 1i * L_mat;
        eigvals = eig(H);  % eigenfrequencies (normalized)

        % Lorentzian power absorption model
        response = 0;
        for n = 1:length(eigvals)
            wn = real(eigvals(n));

            response = response + 1 ./ ((w - wn).^2 + delta^2);
        end

        R_dB(j) = -10 * log10(response);
        R_dB = R_dB - max(R_dB);


    end

    R_dB = R_dB - max(R_dB);  % Normalize so dips go downward

    % Plot
    nexttile;
    plot(f_plot / 1e6, R_dB, 'b', 'LineWidth', 1.5);
    ylim([-50 5]);
    xlim([0 300]);
    title(['\kappa = ' num2str(kappa)]);
    ylabel('Reflection (dB)');
    if idx == length(kappa_values)
        xlabel('Frequency (MHz)');
    end
end

annotation('textarrow', [0.95 0.95], [0.2 0.8], ...
    'String', 'Decreasing \kappa', 'FontSize', 12, 'Color', 'b');

sgtitle('PTX-Symmetric Transformer Simulation');