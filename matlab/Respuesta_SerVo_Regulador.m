

clc
clear
close all

%% =========================================================
% ANALISIS SERVO Y REGULADOR
s = tf('s');

%% =========================================================
% 1. PLANTA IDENTIFICADA
% =========================================================

K_id  = 0.59923;
T1_id = 28.216;
T2_id = 2.5214;

P = K_id/((T1_id*s + 1)*(T2_id*s + 1));

%% =========================================================
% 2. TIEMPO DE SIMULACION
% =========================================================
 

Ts = 1;
t_final = 400;
t = 0:Ts:t_final;

r_unit = ones(size(t));   % escalon unitario para servo
d_unit = ones(size(t));   % escalon unitario de perturbacion

%% =========================================================
% 3. CONTROLADORES CONTINUOS
% =========================================================

% ---------------------------------------------------------
% Controlador 1: PID Tuner 2GdL
% ---------------------------------------------------------

ctrl(1).nombre = 'PID Tuner 2GdL';
ctrl(1).tipo = 'continuo';
ctrl(1).Kp = 5.0753;
ctrl(1).Ti = 16.4054;
ctrl(1).Td = 1.8321;
ctrl(1).Tf = ctrl(1).Td/10;
ctrl(1).beta = 0.2;

% ---------------------------------------------------------
% Controlador 2: Sung et al.
% ---------------------------------------------------------

Kp_sung_base = 14.5848;
alpha_sung = 0.30;

ctrl(2).nombre = 'Sung et al.';
ctrl(2).tipo = 'continuo';
ctrl(2).Kp = alpha_sung*Kp_sung_base;
ctrl(2).Ti = 9.6128;
ctrl(2).Td = 2.9818;
ctrl(2).Tf = ctrl(2).Td/2;
ctrl(2).beta = 0.2;

% ---------------------------------------------------------
% Controlador 3: Sintesis analitica
% ---------------------------------------------------------

ctrl(3).nombre = 'Sintesis analitica';
ctrl(3).tipo = 'continuo';
ctrl(3).Kp = 3.2244;
ctrl(3).Ti = 31.2363;
ctrl(3).Td = 3.6662;
ctrl(3).Tf = ctrl(3).Td/10;
ctrl(3).beta = 0.7226;

%% =========================================================
% 4. CONTROLADOR LGR DISCRETO
% =========================================================


Pz = c2d(P, Ts, 'zoh');
z = tf('z', Ts);

K_lgr = 1.7693;
z0_lgr = 0.95;

C_lgr = K_lgr*(z - z0_lgr)/(z - 1);

ctrl(4).nombre = 'LGR discreto';
ctrl(4).tipo = 'discreto';
ctrl(4).C = C_lgr;
ctrl(4).P = Pz;

%% =========================================================
% 5. LAZOS CERRADOS
% =========================================================

n = length(ctrl);

for i = 1:n

    if strcmp(ctrl(i).tipo, 'continuo')

        Kp = ctrl(i).Kp;
        Ti = ctrl(i).Ti;
        Td = ctrl(i).Td;
        Tf = ctrl(i).Tf;
        beta = ctrl(i).beta;

        % PID industrial 2GdL:
        %
        % u(s) = Cr(s)r(s) - Cy(s)y(s)

        Cr = Kp*(beta + 1/(Ti*s));

        Cy = Kp*(1 + 1/(Ti*s) + ...
            (Td*s)/(Tf*s + 1));

        L = minreal(Cy*P);
        Den = minreal(1 + Cy*P);

        % Servo
        Tyr = minreal((P*Cr)/Den);
        Tur = minreal(Cr/Den);

        % Regulador
        Tyd = minreal(P/Den);
        Tud = minreal(-(Cy*P)/Den);

        % Sensibilidad
        S = minreal(1/Den);

        ctrl(i).Cr = Cr;
        ctrl(i).Cy = Cy;
        ctrl(i).L = L;
        ctrl(i).S = S;
        ctrl(i).Tyr = Tyr;
        ctrl(i).Tur = Tur;
        ctrl(i).Tyd = Tyd;
        ctrl(i).Tud = Tud;

    else

        C = ctrl(i).C;
        P_dis = ctrl(i).P;

        L = minreal(C*P_dis);
        Den = minreal(1 + L);

        % Servo
        Tyr = minreal(L/Den);
        Tur = minreal(C/Den);

        % Regulador
        Tyd = minreal(P_dis/Den);
        Tud = minreal(-L/Den);

        % Sensibilidad
        S = minreal(1/Den);

        ctrl(i).L = L;
        ctrl(i).S = S;
        ctrl(i).Tyr = Tyr;
        ctrl(i).Tur = Tur;
        ctrl(i).Tyd = Tyd;
        ctrl(i).Tud = Tud;

    end

end

%% =========================================================
% 6. SIMULACION SERVO Y REGULADOR
% =========================================================

for i = 1:n

    % Servo ante escalon unitario de referencia
    y_servo = lsim(ctrl(i).Tyr, r_unit, t);
    u_servo = lsim(ctrl(i).Tur, r_unit, t);

    % Regulador ante escalon unitario de perturbacion
    y_reg = lsim(ctrl(i).Tyd, d_unit, t);
    u_reg = lsim(ctrl(i).Tud, d_unit, t);

    ctrl(i).y_servo = y_servo;
    ctrl(i).u_servo = u_servo;
    ctrl(i).y_reg = y_reg;
    ctrl(i).u_reg = u_reg;

    % Indices servo
    [Mpn, ta2, IAE_s, TVu_s] = indices_servo(t, y_servo, u_servo);

    % Indices regulador
    [IAE_r, TVu_r, desv_r] = indices_regulador(t, y_reg, u_reg);

    ctrl(i).Mpn_servo = Mpn;
    ctrl(i).ta2_servo = ta2;
    ctrl(i).IAE_servo = IAE_s;
    ctrl(i).TVu_servo = TVu_s;

    ctrl(i).IAE_reg = IAE_r;
    ctrl(i).TVu_reg = TVu_r;
    ctrl(i).desv_reg = desv_r;

end

%% =========================================================
% 7. ROBUSTEZ
% =========================================================
 
w_min = 1e-4;
w_max = pi/Ts;
w = logspace(log10(w_min), log10(w_max), 3000);

for i = 1:n

    [magS, ~] = bode(ctrl(i).S, w);
    magS = squeeze(magS);

    [Ms, idxMs] = max(magS);
    wMs = w(idxMs);

    ctrl(i).Ms = Ms;
    ctrl(i).wMs = wMs;
    ctrl(i).magS = magS;
    ctrl(i).w = w;

end

%% =========================================================
% 8. GRAFICA: RESPUESTA ANTE ESCALON UNITARIO
% =========================================================

figure('Name', 'Servo - Escalon unitario', 'Color', 'w');

plot(t, r_unit, 'k--', 'LineWidth', 1.6); hold on

plot(t, ctrl(1).y_servo, 'b', 'LineWidth', 1.8);
plot(t, ctrl(2).y_servo, 'r', 'LineWidth', 1.8);
plot(t, ctrl(3).y_servo, 'g', 'LineWidth', 1.8);
plot(t, ctrl(4).y_servo, 'm', 'LineWidth', 1.8);

xlabel('Tiempo [s]')
ylabel('Magnitud')
title('Respuesta ante un escalón unitario')

legend('Escalón unitario', ...
       ctrl(1).nombre, ...
       ctrl(2).nombre, ...
       ctrl(3).nombre, ...
       ctrl(4).nombre, ...
       'Location', 'best')

grid on

%% =========================================================
% 9. GRAFICA: CONTROL EN SERVO
% =========================================================

figure('Name', 'Servo - Esfuerzo de control', 'Color', 'w');

plot(t, ctrl(1).u_servo, 'b', 'LineWidth', 1.8); hold on
plot(t, ctrl(2).u_servo, 'r', 'LineWidth', 1.8);
plot(t, ctrl(3).u_servo, 'g', 'LineWidth', 1.8);
plot(t, ctrl(4).u_servo, 'm', 'LineWidth', 1.8);

xlabel('Tiempo [s]')
ylabel('u(t)')
title('Señal de control ante escalón unitario de referencia')

legend(ctrl(1).nombre, ...
       ctrl(2).nombre, ...
       ctrl(3).nombre, ...
       ctrl(4).nombre, ...
       'Location', 'best')

grid on

%% =========================================================
% 10. GRAFICA: REGULADOR ANTE PERTURBACION UNITARIA
% =========================================================

figure('Name', 'Regulador - Perturbacion unitaria', 'Color', 'w');

yline(0, 'k--', 'LineWidth', 1.4); hold on

plot(t, ctrl(1).y_reg, 'b', 'LineWidth', 1.8);
plot(t, ctrl(2).y_reg, 'r', 'LineWidth', 1.8);
plot(t, ctrl(3).y_reg, 'g', 'LineWidth', 1.8);
plot(t, ctrl(4).y_reg, 'm', 'LineWidth', 1.8);

xlabel('Tiempo [s]')
ylabel('y(t)')
title('Respuesta ante una perturbación unitaria')

legend('Referencia cero', ...
       ctrl(1).nombre, ...
       ctrl(2).nombre, ...
       ctrl(3).nombre, ...
       ctrl(4).nombre, ...
       'Location', 'best')

grid on

%% =========================================================
% 11. GRAFICA: CONTROL EN REGULADOR
% =========================================================

figure('Name', 'Regulador - Esfuerzo de control', 'Color', 'w');

plot(t, ctrl(1).u_reg, 'b', 'LineWidth', 1.8); hold on
plot(t, ctrl(2).u_reg, 'r', 'LineWidth', 1.8);
plot(t, ctrl(3).u_reg, 'g', 'LineWidth', 1.8);
plot(t, ctrl(4).u_reg, 'm', 'LineWidth', 1.8);

xlabel('Tiempo [s]')
ylabel('u(t)')
title('Señal de control ante perturbación unitaria')

legend(ctrl(1).nombre, ...
       ctrl(2).nombre, ...
       ctrl(3).nombre, ...
       ctrl(4).nombre, ...
       'Location', 'best')

grid on

%% =========================================================
% 12. ROBUSTEZ: SENSIBILIDAD
% =========================================================

figure('Name', 'Robustez - Sensibilidad', 'Color', 'w');

semilogx(ctrl(1).w, ctrl(1).magS, 'b', 'LineWidth', 1.8); hold on
semilogx(ctrl(2).w, ctrl(2).magS, 'r', 'LineWidth', 1.8);
semilogx(ctrl(3).w, ctrl(3).magS, 'g', 'LineWidth', 1.8);
semilogx(ctrl(4).w, ctrl(4).magS, 'm', 'LineWidth', 1.8);

xlabel('Frecuencia [rad/s]')
ylabel('|S(j\omega)|')
title('Diagrama de Bode absoluto de sensibilidad')

legend(ctrl(1).nombre, ...
       ctrl(2).nombre, ...
       ctrl(3).nombre, ...
       ctrl(4).nombre, ...
       'Location', 'best')

xlim([w_min w_max])
ylim([0 1.25])
grid on

%% =========================================================
% 13. TABLA DE RESULTADOS
% =========================================================

fprintf('\n=============================================================\n');
fprintf('ANALISIS SERVO Y REGULADOR ANTE ESCALON UNITARIO\n');
fprintf('=============================================================\n\n');

fprintf('Controlador              Ms      Mpn%%    ta2[s]   IAE_s    TVu_s    IAE_r    TVu_r\n');
fprintf('-----------------------------------------------------------------------------------\n');

for i = 1:n
    fprintf('%-22s %6.3f  %7.3f  %7.3f  %7.3f  %7.3f  %7.3f  %7.3f\n', ...
        ctrl(i).nombre, ...
        ctrl(i).Ms, ...
        ctrl(i).Mpn_servo, ...
        ctrl(i).ta2_servo, ...
        ctrl(i).IAE_servo, ...
        ctrl(i).TVu_servo, ...
        ctrl(i).IAE_reg, ...
        ctrl(i).TVu_reg);
end

fprintf('\n\n--- Tabla ---\n');

for i = 1:n
    fprintf('%s & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f \\\\\n', ...
        ctrl(i).nombre, ...
        ctrl(i).Ms, ...
        ctrl(i).Mpn_servo, ...
        ctrl(i).ta2_servo, ...
        ctrl(i).IAE_servo, ...
        ctrl(i).TVu_servo, ...
        ctrl(i).IAE_reg, ...
        ctrl(i).TVu_reg);
end

%% =========================================================
% FUNCIONES LOCALES
% =========================================================

function [Mpn, ta2, IAE, TVu] = indices_servo(t, y, u)

    t = t(:);
    y = y(:);
    u = u(:);

    ref = 1;
    e = ref - y;

    IAE = trapz(t, abs(e));
    TVu = sum(abs(diff(u)));

    Mpn = max(0, (max(y) - ref)/ref*100);

    tol = 0.02*abs(ref);

    idx_out = find(abs(y - ref) > tol, 1, 'last');

    if isempty(idx_out)
        ta2 = 0;
    elseif idx_out < length(t)
        ta2 = t(idx_out + 1);
    else
        ta2 = NaN;
    end

end

function [IAE, TVu, desv_max] = indices_regulador(t, y, u)

    t = t(:);
    y = y(:);
    u = u(:);

    ref = 0;
    e = ref - y;

    IAE = trapz(t, abs(e));
    TVu = sum(abs(diff(u)));

    desv_max = max(abs(y));

end