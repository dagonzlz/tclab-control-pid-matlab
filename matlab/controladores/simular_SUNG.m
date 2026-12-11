clc
clear
close all

%% =========================================================
%  CONTROLADOR SUNG et al.
%  SIMULACION CON SATURACION REAL + ANTI-WINDUP
%  REFERENCIA 75 -> 25 -> 55
%  PUNTO DE OPERACION 75-25-55
% =========================================================

s = tf('s');

%% =========================================================
%  1. PUNTO DE OPERACION
% =========================================================

H1_OP = 75;      % [%]
H2_OP = 25;      % [%]
T1_OP = 55;      % [°C]

u_min_real = 0;      % limite fisico H1 [%]
u_max_real = 100;    % limite fisico H1 [%]

u_min_dev = u_min_real - H1_OP;
u_max_dev = u_max_real - H1_OP;

%% =========================================================
%  2. MODELO SOPDT
% =========================================================

K_id     = 0.59923;
T1_id    = 28.216;
T2_id    = 2.5214;
theta_id = 3.553;

if T2_id > T1_id
    temp = T1_id;
    T1_id = T2_id;
    T2_id = temp;
end

%% =========================================================
%  3. FORMA SUNG
% =========================================================

tau_sung  = sqrt(T1_id*T2_id);
zeta_sung = (T1_id + T2_id)/(2*tau_sung);
k_sung    = K_id;

theta_real = theta_id;
ratio_real = theta_real/tau_sung;

ratio_min = 0.05;
ratio_max = 2.0;

theta_tune = theta_real;

if ratio_real < ratio_min
    theta_tune = ratio_min*tau_sung;
elseif ratio_real > ratio_max
    theta_tune = ratio_max*tau_sung;
end

ratio_sung = theta_tune/tau_sung;

x = ratio_sung;
z = zeta_sung;
k = k_sung;
tau = tau_sung;

%% =========================================================
%  4. SUNG ITAE-2 REGULADOR
% =========================================================

if x < 0.9
    Kp_base = (-0.670 + 0.297*x^(-2.001) + ...
               2.189*x^(-0.766)*z)/k;
else
    Kp_base = (-0.365 + 0.260*(x - 1.400)^2 + ...
               2.189*x^(-0.766)*z)/k;
end

if x < 0.4
    Ti = (2.212*x^(0.520) - 0.300)*tau;
else
    Ti = (-0.975 + 0.910*(x - 1.845)^2 + ...
         (1 - exp(-z/(0.150 + 0.330*x))) * ...
         (5.250 - 0.880*(x - 2.800)^2))*tau;
end

Td = tau/(-1.900 + 1.576*x^(-0.530) + ...
    (1 - exp(-z/(-0.150 + 0.939*x^(-1.121)))) * ...
    (1.450 + 0.969*x^(-1.171)));

%% =========================================================
%  5. PERFIL DE SIMULACION
% =========================================================

dt = 0.5;
t_final = 900;
t = 0:dt:t_final;

t_ref_2 = 250;
t_ref_3 = 450;
t_dist  = 650;

r_real = 75*ones(size(t));
r_real(t >= t_ref_2) = 25;
r_real(t >= t_ref_3) = 55;

r_dev = r_real - T1_OP;

Delta_d = -5;
d_dev = zeros(size(t));
d_dev(t >= t_dist) = Delta_d;

%% =========================================================
%  6.  PARA REDUCIR OSCILACION
% =========================================================


alpha_grid = [0.30 0.25 0.20 0.15 0.12 0.10 0.08 0.06 0.05 0.04 0.03];
beta_grid  = [0.00 0.05 0.10 0.15 0.20];
N_grid     = [2 3 4];

best_score = Inf;

for ia = 1:length(alpha_grid)
    for ib = 1:length(beta_grid)
        for in = 1:length(N_grid)

            alpha_i = alpha_grid(ia);
            beta_i  = beta_grid(ib);
            N_i     = N_grid(in);

            Kp_i = alpha_i*Kp_base;
            Tf_i = Td/N_i;

            sim_i = sim_pid_sopdt_sat( ...
                t, r_dev, d_dev, ...
                K_id, T1_id, T2_id, theta_id, ...
                Kp_i, Ti, Td, Tf_i, beta_i, ...
                H1_OP, T1_OP, u_min_dev, u_max_dev);

            y_i = sim_i.y_real;
            u_i = sim_i.u_real;
            e_i = r_real(:) - y_i(:);

            IAE_i = trapz(t, abs(e_i));
            TVu_i = sum(abs(diff(u_i)));

            idx_step = (t >= t_ref_3) & (t < t_dist);
            y_win = y_i(idx_step);
            t_win = t(idx_step) - t_ref_3;

            ref_final = 55;
            Delta_final = 30;

            Mpn_i = max(0, (max(y_win) - ref_final)/Delta_final*100);

            tol_2 = 0.02*Delta_final;
            idx_out = find(abs(y_win - ref_final) > tol_2, 1, 'last');

            if isempty(idx_out)
                ta2_i = 0;
            elseif idx_out < length(t_win)
                ta2_i = t_win(idx_out + 1);
            else
                ta2_i = 9999;
            end

            % Oscilacion aproximada de salida despues del cambio 25 -> 55
            idx_osc = (t >= 450) & (t <= 650);
            osc_i = sum(abs(diff(y_i(idx_osc))));

            % Penalizacion
            score_i = ...
                0.030*IAE_i + ...
                0.080*TVu_i + ...
                8.000*Mpn_i + ...
                0.050*ta2_i + ...
                2.000*osc_i;

            if score_i < best_score
                best_score = score_i;
                alpha_best = alpha_i;
                beta_best  = beta_i;
                N_best     = N_i;
                sim_best   = sim_i;
            end
        end
    end
end

%% =========================================================
%  7. CONTROLADOR FINAL
% =========================================================

Kp = alpha_best*Kp_base;
Tf = Td/N_best;
Ki = Kp/Ti;
Kd = Kp*Td;
beta = beta_best;

y_total_real = sim_best.y_real;
u_total_real = sim_best.u_real;
u_unsat_real = sim_best.u_unsat_real;
e_total = r_real(:) - y_total_real(:);

%% =========================================================
%  8. INDICES
% =========================================================

IAE_total = trapz(t, abs(e_total));
ISE_total = trapz(t, e_total.^2);
TVu_total = sum(abs(diff(u_total_real)));

idx_final_step = (t >= t_ref_3) & (t < t_dist);
t_win = t(idx_final_step) - t_ref_3;
y_win = y_total_real(idx_final_step);

ref_final = 55;
Delta_final = 30;
tol_2 = 0.02*Delta_final;

Mpn_final = max(0, (max(y_win) - ref_final)/Delta_final*100);

idx_out = find(abs(y_win - ref_final) > tol_2, 1, 'last');

if isempty(idx_out)
    ta2_final = 0;
elseif idx_out < length(t_win)
    ta2_final = t_win(idx_out + 1);
else
    ta2_final = NaN;
end

idx_dist = t >= t_dist;
max_desv_dist = max(abs(y_total_real(idx_dist) - ref_final));

%% =========================================================
%  9. ROBUSTEZ LINEAL APROXIMADA
% =========================================================

if theta_id > 0
    [numD, denD] = pade(theta_id, 3);
    Delay = tf(numD, denD);
else
    Delay = 1;
end

P = K_id*Delay/((T1_id*s + 1)*(T2_id*s + 1));

Cr = Kp*(beta + 1/(Ti*s));
Cy = Kp*(1 + 1/(Ti*s) + (Td*s)/(Tf*s + 1));

L = minreal(Cy*P);
S = minreal(1/(1 + L));

w = logspace(-4, 2, 3000);
[magS, ~] = bode(S, w);
magS = squeeze(magS);

[Ms, idxMs] = max(magS);
wMs = w(idxMs);
Ms_dB = 20*log10(Ms);

[Gm, Pm, Wcg, Wcp] = margin(L);

if isinf(Gm)
    Gm_dB = Inf;
else
    Gm_dB = 20*log10(Gm);
end

%% =========================================================
%  10. MOSTRAR RESULTADOS
% =========================================================

fprintf('\n=============================================================\n');
fprintf('CONTROLADOR SUNG et al.');
fprintf('=============================================================\n');

fprintf('\n--- Modelo ---\n');
fprintf('K_id     = %.5f\n', K_id);
fprintf('T1_id    = %.5f s\n', T1_id);
fprintf('T2_id    = %.5f s\n', T2_id);
fprintf('theta_id = %.5f s\n', theta_id);

fprintf('\n--- Forma Sung ---\n');
fprintf('tau      = %.5f s\n', tau_sung);
fprintf('zeta     = %.5f\n', zeta_sung);
fprintf('theta/tau= %.5f\n', ratio_sung);

fprintf('\n--- Sung base ---\n');
fprintf('Kp_base = %.5f\n', Kp_base);
fprintf('Ti      = %.5f s\n', Ti);
fprintf('Td      = %.5f s\n', Td);

fprintf('\n--- Correccion  ---\n');
fprintf('alpha = %.5f\n', alpha_best);
fprintf('beta  = %.5f\n', beta_best);
fprintf('N     = %.5f\n', N_best);

fprintf('\n--- Parametros finales ---\n');
fprintf('Kp = %.5f\n', Kp);
fprintf('Ti = %.5f s\n', Ti);
fprintf('Td = %.5f s\n', Td);
fprintf('Tf = %.5f s\n', Tf);
fprintf('Ki = %.5f\n', Ki);
fprintf('Kd = %.5f\n', Kd);

fprintf('\n--- Desempeno ---\n');
fprintf('IAE_total = %.4f °C*s\n', IAE_total);
fprintf('ISE_total = %.4f °C^2*s\n', ISE_total);
fprintf('TVu_total = %.4f %%\n', TVu_total);
fprintf('Mpn_final = %.4f %%\n', Mpn_final);
fprintf('ta2_final = %.4f s\n', ta2_final);
fprintf('Desv_dist = %.4f °C\n', max_desv_dist);

fprintf('\n--- Robustez lineal aproximada ---\n');
fprintf('Ms    = %.4f\n', Ms);
fprintf('Ms dB = %.4f dB\n', Ms_dB);
fprintf('PM    = %.4f deg\n', Pm);
fprintf('GM dB = %.4f dB\n', Gm_dB);

fprintf('\n--- Fila para tabla comparativa ---\n');
fprintf('Controlador      Ms      IAE_total   TVu_total   Mpn_final   ta2_final   Desv_dist\n');
fprintf('Sung mejor.   %7.3f  %10.3f  %10.3f  %10.3f  %10.3f  %10.3f\n', ...
    Ms, IAE_total, TVu_total, Mpn_final, ta2_final, max_desv_dist);

%% =========================================================
%  11. GRAFICA PRINCIPAL
% =========================================================

figure('Name', 'Sung et al. - Grafica principal', 'Color', 'w');

yyaxis left
h_ref = plot(t, r_real, 'k--', 'LineWidth', 1.7); hold on
h_y = plot(t, y_total_real, 'b--', 'LineWidth', 2.2);
ylabel('Temperatura T_1 [°C]')

ylim([min([r_real(:); y_total_real(:)]) - 5, ...
      max([r_real(:); y_total_real(:)]) + 5])

yyaxis right
h_u = plot(t, u_total_real, 'r', 'LineWidth', 1.8); hold on
h_d = stairs(t, d_dev, 'g--', 'LineWidth', 2.0);

ylabel('H_1 aplicado [%] / d(t) [% equivalente]')
ylim([-10 110])

xline(t_ref_2, ':k', '75 -> 25', 'LineWidth', 1.1);
xline(t_ref_3, ':k', '25 -> 55', 'LineWidth', 1.1);
xline(t_dist, '--g', 'Perturbación aplicada', 'LineWidth', 1.6);

xlabel('Tiempo [s]')
title('Respuesta del sistema con Sung et al. alrededor del punto 75-25-55')

legend([h_ref h_y h_u h_d], ...
       {'Referencia r(t)', ...
        'Salida T_1(t)', ...
        'H_1 aplicado', ...
        'Perturbación d(t)'}, ...
       'Location', 'best')

grid on

%% =========================================================
%  12. SUBPLOTS PARA INFORME
% =========================================================

figure('Name', 'Sung et al - Subplots informe', 'Color', 'w');

subplot(3,1,1)
plot(t, r_real, 'k--', 'LineWidth', 1.5); hold on
plot(t, y_total_real, 'b', 'LineWidth', 2)
xline(t_ref_2, ':k', '75 -> 25')
xline(t_ref_3, ':k', '25 -> 55')
xline(t_dist, '--g', 'Perturbación aplicada')
xlabel('Tiempo [s]')
ylabel('T_1 [°C]')
title('Sung et al. : referencia y salida')
legend('Referencia r(t)', 'Salida T_1(t)', 'Location', 'best')
grid on

subplot(3,1,2)
plot(t, u_unsat_real, 'r:', 'LineWidth', 1.2); hold on
plot(t, u_total_real, 'r', 'LineWidth', 1.8)
yline(100, 'k:', '100 %')
yline(0, 'k:', '0 %')
xlabel('Tiempo [s]')
ylabel('H_1 [%]')
title('Sung et al. señal de control')
legend('H_1 solicitado', 'H_1 aplicado saturado', 'Location', 'best')
grid on

subplot(3,1,3)
stairs(t, d_dev, 'g--', 'LineWidth', 2)
xline(t_dist, '--g', 'Perturbación aplicada')
xlabel('Tiempo [s]')
ylabel('d(t) [%]')
title('Perturbación equivalente')
legend('Perturbación d(t)', 'Location', 'best')
grid on

%% =========================================================
%  13. SENSIBILIDAD Y MARGENES
% =========================================================

figure('Name', 'Sung et al. - Sensibilidad', 'Color', 'w');
semilogx(w, magS, 'b', 'LineWidth', 2); hold on
yline(Ms, 'r--', sprintf('M_s = %.3f', Ms), 'LineWidth', 1.5)
xlabel('Frecuencia [rad/s]')
ylabel('|S(j\omega)|')
title('Sung et al. : sensibilidad absoluta')
legend('|S(j\omega)|', 'M_s', 'Location', 'best')
grid on

figure('Name', 'Sung et al. - Margenes', 'Color', 'w');
margin(L)
grid on
title('Sung et al. : Bode de L(s) = C_y(s)P(s)')

%% =========================================================
%  FUNCION LOCAL DE SIMULACION
% =========================================================

function sim = sim_pid_sopdt_sat(t, r_dev, d_dev, ...
    K, T1, T2, theta, Kp, Ti, Td, Tf, beta, ...
    H1_OP, T1_OP, u_min_dev, u_max_dev)

    dt = t(2) - t(1);
    Np = length(t);

    ndelay = max(0, round(theta/dt));
    delay_buffer = zeros(ndelay + 1, 1);

    x1 = 0;
    x2 = 0;

    I = 0;
    D = 0;
    y_prev = 0;

    Taw = max(Ti/2, dt);

    y_dev = zeros(Np,1);
    u_dev = zeros(Np,1);
    u_unsat_dev = zeros(Np,1);

    for kk = 1:Np

        y = K*x2;
        y_dev(kk) = y;

        e = r_dev(kk) - y;

        % Derivada filtrada sobre la salida
        if kk == 1
            dy = 0;
        else
            dy = y - y_prev;
        end

        D = (Tf*D + Td*dy)/(Tf + dt);

  
        Pterm = Kp*(beta*r_dev(kk) - y);
        u_unsat = Pterm + I - Kp*D;

        u_sat = min(max(u_unsat, u_min_dev), u_max_dev);

        % Anti-windup por back-calculation
        I_dot = (Kp/Ti)*e + (u_sat - u_unsat)/Taw;
        I = I + I_dot*dt;

        u_dev(kk) = u_sat;
        u_unsat_dev(kk) = u_unsat;

        % Entrada equivalente a planta con perturbacion
        plant_input_now = u_sat + d_dev(kk);

        delay_buffer = [plant_input_now; delay_buffer(1:end-1)];
        plant_input_delayed = delay_buffer(end);

  
        x1 = x1 + dt*((plant_input_delayed - x1)/T1);
        x2 = x2 + dt*((x1 - x2)/T2);

        y_prev = y;
    end

    sim.y_dev = y_dev;
    sim.u_dev = u_dev;
    sim.u_unsat_dev = u_unsat_dev;

    sim.y_real = T1_OP + y_dev;
    sim.u_real = H1_OP + u_dev;
    sim.u_unsat_real = H1_OP + u_unsat_dev;
end