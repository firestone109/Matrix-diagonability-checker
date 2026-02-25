clear; clc; close all;


%% 1: Autovalori Ben Spaziati (Molt. 1)
fprintf('---------------------------------------------------\n');
fprintf('TEST 1: Autovalori Ben Spaziati\n');

target_vals_distinct = [-7, -3, 0, 2, 6];
J_distinct = diag(target_vals_distinct);    
[Q1, ~] = qr(randn(size(J_distinct)));      
A_distinct = Q1' * J_distinct * Q1;         

eigs_found_1 = eig(A_distinct);            

figure(1);
plot(real(eigs_found_1), imag(eigs_found_1), 'b--o', 'MarkerSize',8, 'LineWidth',2);
title('1: Autovalori Ben Spaziati (Molt. 1)');
xlabel('Parte Reale'); ylabel('Parte Immaginaria'); grid on;

fprintf('Autovalori trovati da eig():\n');
disp(eigs_found_1.');

fprintf('Verifica Molteplicità Geometrica: (Attesa 1 per tutti) \n');
for i = 1:length(target_vals_distinct)
    val = target_vals_distinct(i);
    geo_mult = multgeo(A_distinct, val, 10*max(size(A_distinct)) * norm(A_distinct, 'inf') * eps);    %uso formula standard per errore (norma infinito * eps)
    fprintf('Autovalore %2d -> Molteplicità geometrica: %d\n', val, geo_mult);                        % * size per  errore accumulato con LU
end
fprintf('\n');

tic;
fprintf('Verifica Molteplicità Algebrica: (Attesa 1 per tutti) \n');       % Per multalg mantengo una tolleranza standard 
for i = 1:length(target_vals_distinct)                                     % per evitare problemi di scaling del determinante
    val = target_vals_distinct(i);
    [lambda, alg_mult,~] = multalg(A_distinct, val+0.2, 1e-5, 10, 200);
    fprintf('Autovalore Stimato %.14f -> Molteplicità algebrica: %d\n', lambda, alg_mult);
end
t=toc;
fprintf('Tempo esecuzione multalg: %d\n', t);


%% 2: Autovalori Clusterizzati (Molt. 1-2)
fprintf('\n---------------------------------------------------\n');
fprintf('TEST 2: Autovalori Clusterizzati (Stress Test)\n');

% Blocco Jordan 2x2. Vicini: 5.1 e 4.9
J_cluster = blkdiag([5, 1; 0, 5], 5.1, 4.9);
[Q2, ~] = qr(randn(size(J_cluster))); 
A_cluster = Q2' * J_cluster * Q2; 

eigs_found_2 = eig(A_cluster);

figure(2);
plot(real(eigs_found_2), imag(eigs_found_2), 'y--o', 'MarkerSize',8, 'LineWidth',2);
title('2: Cluster attorno a 5');
xlabel('Parte Reale'); ylabel('Parte Immaginaria'); grid on;

fprintf('Autovalori nel cluster:\n');
disp(eigs_found_2.');

target_cluster_val = 5;
geo_mult_cluster = multgeo(A_cluster, target_cluster_val, 50*max(size(A_cluster)) * norm(A_cluster, 'inf') * eps);
fprintf('Analisi Autovalore 5 (Difettoso):\n');
fprintf('-> Molteplicità geometrica calcolata: %d (Attesa: 1)\n', geo_mult_cluster);

% Stima della molteplicità algebrica
% Partiamo da 5.01 per cadere nel bacino giusto ma non esattamente sopra
tic;
it_standard1 = 10; max_it_mod2 = 100; 
[eig_est_2, alg_mult_est_2, flag_2] = multalg(A_cluster, 5.01, 1e-6, it_standard1, max_it_mod2);

fprintf(' -> multalg risultati:\n');
fprintf(' Lambda stimato: %.5f\n', eig_est_2);
fprintf(' Molt. algebrica: %d (Attesa:  2)\n', alg_mult_est_2);
fprintf(' Flag Successo: %d\n', flag_2);

t=toc;
fprintf('Tempo esecuzione multalg: %d\n', t);

fprintf('\n>>> VERDETTO TEST 2: ');
if geo_mult_cluster < alg_mult_est_2
    fprintf('LA MATRICE NON È DIAGONALIZZABILE (Difettosa)\n');
    fprintf('Motivo: m_geo (%d) < m_alg (%d) per lambda ~ 5\n', geo_mult_cluster, alg_mult_est_2);
else
    fprintf('LA MATRICE SEMBRA DIAGONALIZZABILE\n');
end


%% TEST 3: Autovalori con Molteplicità Alta (Molt. 3-7)
fprintf('\n---------------------------------------------------\n');
fprintf('TEST 3: Autovalori con Molteplicità Alta\n');

Block8 = 8 * eye(4) + diag(ones(3,1), 1); 
Block6 = 6 * eye(2) + diag(ones(1,1), 1); 
J_high_mult = blkdiag(3, Block8, Block6); 
[Q3, ~] = qr(randn(size(J_high_mult)));
A_high_mult = Q3' * J_high_mult * Q3;     

eigs_found_3 = eig(A_high_mult);          

figure(3);
plot(real(eigs_found_3), imag(eigs_found_3), 'r--s', 'MarkerSize',10, 'LineWidth',2);
title('Test 3: Alta Molteplicità (8)');
xlabel('Parte Reale'); ylabel('Parte Immaginaria'); grid on;

% Aggiungo al grafico un cerchio per vedere come si dispongono gli
% autovalori ad alta molteplicità algebrica
hold on;                                                    %Per disegnare sopra grafico precedente

idx_cluster_8 = find(abs(eigs_found_3 - 8) < 1);            %trovo autovalori in un raggio di 1 da target (centro)
raggio_medio = mean(abs(eigs_found_3(idx_cluster_8) - 8));  %media aritmetica valore assoluto distanze dal centro = raggio

theta_plot = linspace(0, 2*pi, 200);                        %vettore di angoli, 200 punti equispaziati
x_cerchio = 8 + raggio_medio * cos(theta_plot);             %calcolo le x = x_centro + R * cos(theta)
y_cerchio = 0 + raggio_medio * sin(theta_plot);             %calcolo le y = y_centro + R * cos(theta)

plot(x_cerchio, y_cerchio, 'g-', 'LineWidth', 1.5);
legend('Autovalori Calcolati', 'Perturbazione (Radici dell''Unità)');
hold off;



% Calcoliamo le molteplicità geometriche:
geo_mult_3 = multgeo(A_high_mult, 3, 10*max(size(A_high_mult)) * norm(A_high_mult, 'inf') * eps);
geo_mult_8 = multgeo(A_high_mult, 8, 10*max(size(A_high_mult)) * norm(A_high_mult, 'inf') * eps);
geo_mult_6 = multgeo(A_high_mult, 6, 10*max(size(A_high_mult)) * norm(A_high_mult, 'inf') * eps);

fprintf('Verifica Molteplicità Geometriche (Attesa 1 per tutti):\n');
fprintf('Lambda 3 -> Geo: %d\n', geo_mult_3);
fprintf('Lambda 8 -> Geo: %d\n', geo_mult_8);
fprintf('Lambda 6 -> Geo: %d\n', geo_mult_6);

tic;
% Argomenti per stima della molt. algebrica
start_guess = 8.5;   
toll2 = 1e-5;   
it_standard2 = 5;     
max_it_mod2 = 500;       

[eig_est_3, alg_mult_est_3, flag_3] = multalg(A_high_mult, start_guess, toll2, it_standard2, max_it_mod2);  % eseguo stima molt. algebrica

fprintf('\nAnalisi Molteplicità Algebrica Lambda ~ 8 (Start: %.2f):\n', start_guess);
fprintf('-> Lambda stimato: %.5f\n', eig_est_3);
fprintf('-> Molt. algebrica stimata: %d (Attesa: 4)\n', alg_mult_est_3);
fprintf('-> Flag Successo: %d\n', flag_3);
t=toc;
fprintf('Tempo esecuzione multalg: %d\n', t);

if flag_3 == 0
    fprintf('     (ATTENZIONE: Convergenza non raggiunta)\n');  
end


fprintf('\n>>> VERDETTO TEST 3: ');
% Caso A: L'algoritmo ha trovato una molteplicità > 1
if alg_mult_est_3 > geo_mult_8
    fprintf('LA MATRICE NON È DIAGONALIZZABILE (Difettosa)\n');
    fprintf('Motivo: m_geo (%d) < m_alg stimata (%d)\n', geo_mult_8, alg_mult_est_3);

% Caso B: L'algoritmo ha fallito (Flag 0), tipico di alta molteplicità
elseif flag_3 == 0
    fprintf('LA MATRICE NON È DIAGONALIZZABILE (Fortemente Difettosa)\n');
    fprintf('Motivo: Convergenza fallita a causa delle perturbazioni su cluster multiplo, ma m_geo = %d.\n', geo_mult_8);
    fprintf('(Il grafico conferma la presenza di radici multiple (m_alg quindi > 1) e m_geo=1)\n');

% Caso C: alg_mult_est_3 = geo_mult_8, flag!=0 (impossibile per il nostro test che capiti ma aggiungo per completezza)
else
    fprintf('RISULTATO INCERTO o DIAGONALIZZABILE (Controllare Grafico)\n');
end

