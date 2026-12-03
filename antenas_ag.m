%% ========================================================================
%  AED - Inteligencia Artificial (PUC-GO)
%  Algoritmo Genetico para Posicionamento de Antenas
%
%  Regiao quadrada de 200 km^2 (1o quadrante), antenas com raio de 10 km,
%  no maximo 5 antenas. Maximiza cobertura e minimiza o numero de antenas.
%
%  Requer MATLAB R2016b ou superior (funcoes locais em script).
%  Nao usa nenhum toolbox.
% ========================================================================
clear; clc; close all;

%% 1) PARAMETROS ----------------------------------------------------------
% Problema
cfg.areaTotal = 200;                 % km^2
cfg.L         = sqrt(cfg.areaTotal); % lado do quadrado (~14,142 km)
cfg.R         = 10;                  % raio de cada antena (km)
cfg.maxAnt    = 5;                   % maximo de antenas

% Algoritmo Genetico
cfg.pop     = 100;        % tamanho da populacao
cfg.ger     = 100;        % numero de geracoes
cfg.pc      = 0.85;       % taxa de cruzamento
cfg.pm      = 0.10;       % taxa de mutacao (por gene)
cfg.sigma   = 0.10*cfg.L; % desvio padrao da mutacao gaussiana (km)
cfg.elite   = 2;          % quantidade de individuos preservados (elitismo)
cfg.torneio = 3;          % tamanho do torneio (selecao)
cfg.alpha   = 0.3;        % extensao do cruzamento BLX-alpha

% Funcao fitness: wCob*cobertura + wAnt*(1 - nAntenas/maxAnt)
cfg.wCob = 0.85;          % peso da cobertura (fracao 0..1)
cfg.wAnt = 0.15;          % peso da economia de antenas

% Avaliacao e experimento
cfg.res  = 0.1;           % resolucao da grade para calcular area (km)
cfg.nExec = 10;           % execucoes independentes (minimo exigido: 10)
cfg.seed  = 42;           % semente base (reprodutibilidade)
cfg.estudoParametros = false; % true = roda tambem a analise de parametros (DEMORA varios minutos)
cfg.pastaFiguras = 'figuras'; % os graficos sao salvos como PNG nesta pasta
if ~exist(cfg.pastaFiguras,'dir'), mkdir(cfg.pastaFiguras); end

cfg = prepararGrade(cfg);

%% 2) EXECUCOES INDEPENDENTES --------------------------------------------
fprintf('Executando %d vezes o AG...\n', cfg.nExec);
resultados = cell(cfg.nExec,1);
for e = 1:cfg.nExec
    rng(cfg.seed + e);
    resultados{e} = executarAG(cfg);
    fprintf('Exec %2d | fitness = %.4f | cobertura = %6.2f%% | antenas = %d\n', ...
        e, resultados{e}.fit, 100*resultados{e}.cob, resultados{e}.n);
end

fitFinal = cellfun(@(r) r.fit, resultados);
cobFinal = cellfun(@(r) r.cob, resultados)*100;
nFinal   = cellfun(@(r) r.n,   resultados);

[~, ib] = max(fitFinal);
melhor  = resultados{ib};

fprintf('\n===== ESTATISTICAS (%d execucoes) =====\n', cfg.nExec);
fprintf('Fitness   : media %.4f | desvio %.4f | min %.4f | max %.4f\n', ...
    mean(fitFinal), std(fitFinal), min(fitFinal), max(fitFinal));
fprintf('Cobertura : media %.2f%% | desvio %.3f | min %.2f%% | max %.2f%%\n', ...
    mean(cobFinal), std(cobFinal), min(cobFinal), max(cobFinal));
fprintf('Antenas   : media %.2f | min %d | max %d\n', ...
    mean(nFinal), min(nFinal), max(nFinal));

%% 3) MELHOR SOLUCAO ------------------------------------------------------
N = cfg.maxAnt;
x = melhor.ind(1:N); y = melhor.ind(N+1:2*N); a = melhor.ind(2*N+1:3*N) > 0.5;
fprintf('\n===== MELHOR SOLUCAO (execucao %d) =====\n', ib);
k = 0;
for i = find(a)
    k = k + 1;
    fprintf('Antena %d: x = %.4f km | y = %.4f km\n', k, x(i), y(i));
end
fprintf('Quantidade de antenas : %d\n', melhor.n);
fprintf('Area coberta          : %.4f km^2 de %.0f km^2\n', melhor.cob*cfg.areaTotal, cfg.areaTotal);
fprintf('Percentual de cobertura: %.2f%%\n', 100*melhor.cob);
fprintf('Fitness               : %.4f\n', melhor.fit);

%% 4) GRAFICOS ------------------------------------------------------------
% 4.1 Regiao, antenas e areas de cobertura (melhor solucao)
figure('Name','Melhor solucao','Color','w');
mask = double(reshape(mascaraCobertura(melhor.ind, cfg), cfg.nGrade, cfg.nGrade));
imagesc(cfg.centros, cfg.centros, mask, [0 1]); axis xy equal; hold on;
colormap([1 1 1; 0.70 0.85 1]);
rectangle('Position',[0 0 cfg.L cfg.L],'EdgeColor','k','LineWidth',2);
th = linspace(0, 2*pi, 300);
k = 0;
for i = find(a)
    k = k + 1;
    plot(x(i)+cfg.R*cos(th), y(i)+cfg.R*sin(th), 'b-', 'LineWidth', 1.5);
    plot(x(i), y(i), 'r^', 'MarkerFaceColor','r', 'MarkerSize', 9);
    text(x(i)+0.3, y(i)+0.3, sprintf('A%d',k), 'FontWeight','bold');
end
xlim([-1 cfg.L+1]); ylim([-1 cfg.L+1]);
xlabel('x (km)'); ylabel('y (km)');
title(sprintf('Melhor solucao: %d antena(s), cobertura %.2f%%, fitness %.4f', ...
    melhor.n, 100*melhor.cob, melhor.fit));
grid on;
drawnow;
saveas(gcf, fullfile(cfg.pastaFiguras,'1_melhor_solucao.png'));

% 4.2 Evolucao do fitness e da area coberta (melhor execucao)
figure('Name','Evolucao','Color','w');
subplot(1,2,1);
plot(1:cfg.ger, melhor.histBest, 'b-', 'LineWidth', 2); hold on;
plot(1:cfg.ger, melhor.histMedia, 'r--', 'LineWidth', 1.5);
xlabel('Geracao'); ylabel('Fitness'); grid on;
legend('Melhor','Media da populacao','Location','southeast');
title('Evolucao do fitness (melhor execucao)');
subplot(1,2,2);
plot(1:cfg.ger, melhor.histArea, 'g-', 'LineWidth', 2);
xlabel('Geracao'); ylabel('Area coberta (km^2)'); grid on;
title('Area coberta pelo melhor individuo');
drawnow;
saveas(gcf, fullfile(cfg.pastaFiguras,'2_evolucao_fitness_area.png'));

% 4.3 Todas as execucoes
figure('Name','Todas as execucoes','Color','w');
subplot(1,2,1); hold on;
for e = 1:cfg.nExec
    plot(1:cfg.ger, resultados{e}.histBest, 'LineWidth', 1);
end
xlabel('Geracao'); ylabel('Melhor fitness'); grid on;
title(sprintf('Convergencia nas %d execucoes', cfg.nExec));
subplot(1,2,2);
bar(1:cfg.nExec, fitFinal); xlabel('Execucao'); ylabel('Fitness final'); grid on;
title('Fitness final por execucao');
drawnow;
saveas(gcf, fullfile(cfg.pastaFiguras,'3_todas_execucoes.png'));
fprintf('\nGraficos salvos na pasta "%s".\n', cfg.pastaFiguras);

%% 5) ANALISE DO EFEITO DOS PARAMETROS (opcional) -------------------------
if cfg.estudoParametros
    estudoParametros(cfg);
end

%% ========================================================================
%  FUNCOES LOCAIS
% ========================================================================

function cfg = prepararGrade(cfg)
% Grade de pontos (centro de celulas) usada para calcular a area coberta.
% Area coberta = (pontos cobertos / total de pontos) * 200 km^2.
% Sobreposicoes nao sao contadas duas vezes, pois usamos a UNIAO das
% mascaras de cobertura de cada antena.
cfg.nGrade = round(cfg.L / cfg.res);
h = cfg.L / cfg.nGrade;
cfg.centros = ((1:cfg.nGrade) - 0.5) * h;
[GX, GY] = meshgrid(cfg.centros, cfg.centros);
cfg.GX = GX(:);
cfg.GY = GY(:);
end

function mask = mascaraCobertura(ind, cfg)
N = cfg.maxAnt;
x = ind(1:N); y = ind(N+1:2*N); a = ind(2*N+1:3*N) > 0.5;
mask = false(numel(cfg.GX), 1);
for i = find(a)
    mask = mask | ((cfg.GX - x(i)).^2 + (cfg.GY - y(i)).^2 <= cfg.R^2);
end
end

function [fit, cob, n] = avaliar(ind, cfg)
N = cfg.maxAnt;
n   = sum(ind(2*N+1:3*N) > 0.5);
cob = mean(mascaraCobertura(ind, cfg));      % fracao da regiao coberta (0..1)
fit = cfg.wCob*cob + cfg.wAnt*(1 - n/N);     % cobertura alta e poucas antenas
end

function ind = reparar(ind, cfg)
% Mantem antenas dentro da regiao e garante pelo menos 1 antena ativa.
N = cfg.maxAnt;
ind(1:2*N) = min(max(ind(1:2*N), 0), cfg.L);
if ~any(ind(2*N+1:3*N) > 0.5)
    ind(2*N + randi(N)) = 1;
end
end

function P = inicializarPopulacao(cfg)
N = cfg.maxAnt;
P = zeros(cfg.pop, 3*N);
for k = 1:cfg.pop
    ind = [rand(1,2*N)*cfg.L, double(rand(1,N) < 0.6)];
    P(k,:) = reparar(ind, cfg);
end
end

function pai = selecaoTorneio(P, fit, cfg)
cand = randi(size(P,1), cfg.torneio, 1);
[~, w] = max(fit(cand));
pai = P(cand(w), :);
end

function [f1, f2] = cruzamento(p1, p2, cfg)
% Coordenadas: BLX-alpha | Flags de ativacao: cruzamento uniforme
N = cfg.maxAnt;
f1 = p1; f2 = p2;
for j = 1:2*N
    lo = min(p1(j), p2(j)); hi = max(p1(j), p2(j)); d = hi - lo;
    f1(j) = (lo - cfg.alpha*d) + rand*d*(1 + 2*cfg.alpha);
    f2(j) = (lo - cfg.alpha*d) + rand*d*(1 + 2*cfg.alpha);
end
for j = 2*N+1:3*N
    if rand < 0.5
        f1(j) = p2(j); f2(j) = p1(j);
    end
end
f1 = reparar(f1, cfg);
f2 = reparar(f2, cfg);
end

function ind = mutacao(ind, cfg)
% Coordenadas: ruido gaussiano | Flags: inversao de bit
N = cfg.maxAnt;
for j = 1:2*N
    if rand < cfg.pm
        ind(j) = ind(j) + cfg.sigma*randn;
    end
end
for j = 2*N+1:3*N
    if rand < cfg.pm
        ind(j) = 1 - (ind(j) > 0.5);
    end
end
ind = reparar(ind, cfg);
end

function res = executarAG(cfg)
P = inicializarPopulacao(cfg);
histBest  = zeros(cfg.ger, 1);
histMedia = zeros(cfg.ger, 1);
histArea  = zeros(cfg.ger, 1);

for g = 1:cfg.ger
    % Avaliacao
    fit = zeros(cfg.pop, 1); cob = zeros(cfg.pop, 1);
    for k = 1:cfg.pop
        [fit(k), cob(k)] = avaliar(P(k,:), cfg);
    end
    [fitOrd, idx] = sort(fit, 'descend');
    histBest(g)  = fitOrd(1);
    histMedia(g) = mean(fit);
    histArea(g)  = cob(idx(1)) * cfg.areaTotal;

    % Nova populacao
    Pn = zeros(size(P));
    Pn(1:cfg.elite, :) = P(idx(1:cfg.elite), :);   % elitismo
    k = cfg.elite;
    while k < cfg.pop
        p1 = selecaoTorneio(P, fit, cfg);
        p2 = selecaoTorneio(P, fit, cfg);
        if rand < cfg.pc
            [f1, f2] = cruzamento(p1, p2, cfg);
        else
            f1 = p1; f2 = p2;
        end
        f1 = mutacao(f1, cfg);
        f2 = mutacao(f2, cfg);
        k = k + 1; Pn(k,:) = f1;
        if k < cfg.pop
            k = k + 1; Pn(k,:) = f2;
        end
    end
    P = Pn;
end

% Avaliacao final
fit = zeros(cfg.pop, 1); cob = zeros(cfg.pop, 1); nn = zeros(cfg.pop, 1);
for k = 1:cfg.pop
    [fit(k), cob(k), nn(k)] = avaliar(P(k,:), cfg);
end
[~, ib] = max(fit);
res.ind = P(ib,:);
res.fit = fit(ib);
res.cob = cob(ib);
res.n   = nn(ib);
res.histBest = histBest;
res.histMedia = histMedia;
res.histArea = histArea;
res.geracaoConv = find(histBest >= max(histBest) - 1e-9, 1);
end

function estudoParametros(cfg)
% Varia um parametro por vez (os demais ficam no valor base) e mede
% o efeito sobre fitness final, cobertura, nº de antenas e velocidade
% de convergencia.
fprintf('\n===== ANALISE DO EFEITO DOS PARAMETROS =====\n');
variacoes = { 'pop',   [10 30 100 200];
              'pc',    [0.3 0.6 0.85 1.0];
              'pm',    [0.01 0.05 0.10 0.30];
              'elite', [0 2 5 10] };

linhas = {}; 
fprintf('%-6s %-6s | %-10s %-9s | %-8s %-7s | %-10s\n', ...
    'param','valor','fit media','fit desv','cob %','antenas','gen conv.');
for v = 1:size(variacoes,1)
    nome = variacoes{v,1};
    for valor = variacoes{v,2}
        c = cfg; c.(nome) = valor;
        f = zeros(cfg.nExec,1); cb = f; nn = f; gc = f;
        for e = 1:cfg.nExec
            rng(1000 + e);
            r = executarAG(c);
            f(e) = r.fit; cb(e) = 100*r.cob; nn(e) = r.n; gc(e) = r.geracaoConv;
        end
        fprintf('%-6s %-6g | %-10.4f %-9.4f | %-8.2f %-7.2f | %-10.1f\n', ...
            nome, valor, mean(f), std(f), mean(cb), mean(nn), mean(gc));
        linhas(end+1,:) = {nome, valor, mean(f), std(f), mean(cb), mean(nn), mean(gc)}; %#ok<AGROW>
    end
end
T = cell2table(linhas, 'VariableNames', ...
    {'Parametro','Valor','FitnessMedio','FitnessDesvio','CoberturaPct','AntenasMedia','GeracaoConvergencia'});
writetable(T, 'estudo_parametros.csv');
fprintf('\nTabela salva em estudo_parametros.csv\n');
end
