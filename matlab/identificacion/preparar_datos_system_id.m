
clc
clear
close all

%% =========================================================
%  PREPARAR DATOS PARA SYSTEM IDENTIFICATION TOOLBOX
% =========================================================
% Este script:
% 1. Lee el CSV del Arduino.
% 2. Usa Time, H1 y T1.
% 3. Detecta el primer escalón de H1.
% 4. Usa el primer escalón para identificación.
% 5. Usa el resto de datos para validación.
% 6. Crea los objetos data_id y data_val para importarlos en la app.

%% =========================================================
%  CARGAR DATOS
% =========================================================
datos = readtable('tclab_dyn_data1_75_25_55.csv');

t = datos.Time(:);   % Tiempo Arduino [s]
u = datos.H1(:);     % Entrada H1 [%]
y = datos.T1(:);     % Salida T1 [°C]

% Ordenar por seguridad
[t, idx_sort] = sort(t);
u = u(idx_sort);
y = y(idx_sort);

% Eliminar tiempos repetidos
[t, idx_unique] = unique(t, 'stable');
u = u(idx_unique);
y = y(idx_unique);

% Tiempo de muestreo
Ts = median(diff(t));

% Verificar si el tiempo es uniforme
dt = diff(t);

if max(abs(dt - Ts)) > 1e-6
    warning('El tiempo no es perfectamente uniforme. Se interpola a una malla uniforme.');

    t_uniform = (t(1):Ts:t(end))';
    u_uniform = interp1(t, u, t_uniform, 'previous', 'extrap');
    y_uniform = interp1(t, y, t_uniform, 'linear', 'extrap');

    t = t_uniform;
    u = u_uniform;
    y = y_uniform;

    Ts = median(diff(t));
end

%% =========================================================
%  DETECTAR ESCALONES EN H1
% =========================================================
du = abs(diff(u));

if isempty(du)
    error('No hay suficientes datos para detectar escalones.');
end

max_du = max(du);

if max_du < 1e-9
    error('No se detectó ningún cambio en H1.');
end

% Umbral para detectar saltos importantes
umbral = max(0.05*max_du, 0.5);

idx_cambios = find(du >= umbral) + 1;

if isempty(idx_cambios)
    [~, idxmax] = max(du);
    idx_cambios = idxmax + 1;
end

% Agrupar cambios cercanos
min_sep = 5;
idx_steps = idx_cambios(1);

for k = 2:length(idx_cambios)
    if idx_cambios(k) - idx_steps(end) > min_sep
        idx_steps(end+1,1) = idx_cambios(k); %#ok<SAGROW>
    end
end

%% =========================================================
%  DEFINIR VENTANA DE IDENTIFICACIÓN Y VALIDACIÓN
% =========================================================
% Primer escalón detectado
idx_step_1 = idx_steps(1);
t_step_1 = t(idx_step_1);

% Fin del primer escalón: antes del segundo cambio de entrada
if length(idx_steps) >= 2
    idx_fin_1 = idx_steps(2) - 1;
else
    idx_fin_1 = find(t <= t(1) + 200, 1, 'last');
end

if isempty(idx_fin_1)
    idx_fin_1 = length(t);
end

% Seguridad: si queda muy corto, usar hasta 200 s
if idx_fin_1 <= idx_step_1 + 20
    idx_fin_1 = find(t <= t(1) + 200, 1, 'last');
end

if isempty(idx_fin_1)
    idx_fin_1 = length(t);
end

% Ventana de identificación: desde el inicio hasta el final del primer escalón
idx_ident = 1:idx_fin_1;

% Ventana de validación: datos posteriores
idx_valid = idx_fin_1+1:length(t);

if isempty(idx_valid)
    warning('No hay datos posteriores para validación. Se usará la misma ventana de identificación como validación.');
    idx_valid = idx_ident;
end

t_id = t(idx_ident);
u_id = u(idx_ident);
y_id = y(idx_ident);

t_val = t(idx_valid);
u_val = u(idx_valid);
y_val = y(idx_valid);

%% =========================================================
%  TRABAJAR EN VARIABLES DE DESVIACIÓN
% =========================================================
% Para identificar modelos lineales alrededor del punto de operación,
% se eliminan los valores iniciales.

u0_id = mean(u_id(1:min(10,length(u_id))));
y0_id = mean(y_id(1:min(10,length(y_id))));

u_id_dev = u_id - u0_id;
y_id_dev = y_id - y0_id;

% Para validación se usa el mismo offset del conjunto de identificación
u_val_dev = u_val - u0_id;
y_val_dev = y_val - y0_id;

%% =========================================================
%  CREAR OBJETOS iddata
% =========================================================
data_id = iddata(y_id_dev, u_id_dev, Ts);
data_id.InputName = 'H1';
data_id.OutputName = 'T1';
data_id.InputUnit = '%';
data_id.OutputUnit = 'degC';
data_id.TimeUnit = 'seconds';
data_id.Name = 'Identificacion_primer_escalon';

data_val = iddata(y_val_dev, u_val_dev, Ts);
data_val.InputName = 'H1';
data_val.OutputName = 'T1';
data_val.InputUnit = '%';
data_val.OutputUnit = 'degC';
data_val.TimeUnit = 'seconds';
data_val.Name = 'Validacion_datos_restantes';

%% =========================================================
%  MOSTRAR INFORMACIÓN
% =========================================================
fprintf('\n=============================================================\n');
fprintf('DATOS PREPARADOS PARA SYSTEM IDENTIFICATION\n');
fprintf('=============================================================\n');

fprintf('Ts = %.4f s\n', Ts);
fprintf('Primer escalón detectado en t = %.4f s\n', t_step_1);
fprintf('Fin de ventana de identificación en t = %.4f s\n', t(idx_fin_1));

fprintf('\nOffsets usados:\n');
fprintf('u0 = %.4f %%\n', u0_id);
fprintf('y0 = %.4f °C\n', y0_id);

fprintf('\nObjetos creados en Workspace:\n');
fprintf('data_id  -> primer escalón para identificar\n');
fprintf('data_val -> datos restantes para validar\n');

whos data_id data_val t_id u_id y_id t_val u_val y_val Ts

%% =========================================================
%  GRÁFICA PARA VERIFICAR EL CORTE
% =========================================================
figure('Name', 'Ventanas para System Identification', 'Color', 'w');

subplot(2,1,1)
plot(t, y, 'k', 'LineWidth', 1.5); hold on
plot(t_id, y_id, 'b', 'LineWidth', 2)
plot(t_val, y_val, 'r', 'LineWidth', 1.5)
xline(t_step_1, 'g--', 'Inicio primer escalón')
xline(t(idx_fin_1), 'm--', 'Fin identificación')
ylabel('T1 [°C]')
legend('Datos completos', 'Identificación', 'Validación', 'Inicio escalón', 'Fin identificación', ...
       'Location', 'best')
grid on

subplot(2,1,2)
stairs(t, u, 'k', 'LineWidth', 1.5); hold on
stairs(t_id, u_id, 'b', 'LineWidth', 2)
stairs(t_val, u_val, 'r', 'LineWidth', 1.5)
xline(t_step_1, 'g--', 'Inicio primer escalón')
xline(t(idx_fin_1), 'm--', 'Fin identificación')
xlabel('Tiempo [s]')
ylabel('H1 [%]')
legend('Entrada completa', 'Identificación', 'Validación', 'Location', 'best')
grid on

%% =========================================================
%  ABRIR SYSTEM IDENTIFICATION
% =========================================================
systemIdentification