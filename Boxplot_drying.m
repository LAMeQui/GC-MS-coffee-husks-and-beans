clear all; close all; clc;

cd('C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Artigo_cascas\Meus_dados\Boxplot_correção artigo');

%% Configuração

% Rótulo da versão dos dados (entra no nome dos arquivos de saída)
rotuloVersao = 'secagem';        % ex.: 'TPA' ou 'semTPA'

% Rótulos dos grupos (classe 1 e classe 2)
labelGrupo1 = 'Oven-dried';      % classe 1
labelGrupo2 = 'Lyophilized';     % classe 2

% Cores dos grupos
corGrupo1 = [0.600 0.110 0.200]; % vinho (Oven-dried, como na PCA)
corGrupo2 = [1.000 0.800 0.000]; % amarelo (Lyophilized, como na PCA)
corLinha  = [0.20 0.20 0.20];    % cinza escuro das linhas

% Pasta de saída (tabela e figuras): pasta atual
pastaSaida = pwd;

% Bootstrap para o IC 95% do tamanho de efeito
nBoot = 5000;
rng(1);                          % semente fixa: resultados reprodutíveis

%% Importação dos dados

load('matlab_samples_cascas.mat');
load('matlab_features_cascas.mat');
load('matlab_class (y)_cascas.mat');
load('matlab_area_cascas.mat');

% Nomes das amostras
samples = sample_names_pca_all;

% Classes
classe = group_pca_all(:);

% Nomes das variáveis
varNames = cellstr(feature_names_pca_all);

% Número de variáveis (metabólitos)
numVars = length(varNames);

% Matriz de dados
X = Xauto_all;

%% Identificação das amostras pareadas

% Converte os nomes para células de caracteres
samples = cellstr(samples);
samples = samples(:);

% Identifica grupo 1 (classe 1) e grupo 2 (classe 2)
idx_g1 = classe == 1;
idx_g2 = classe == 2;

% Nomes das amostras de cada grupo
samples_g1 = samples(idx_g1);
samples_g2 = samples(idx_g2);

% Extrai o número da identificação das amostras
% Exemplo: C39 -> 39
%          G39 -> 39

num_g1 = zeros(length(samples_g1),1);
num_g2 = zeros(length(samples_g2),1);

for i = 1:length(samples_g1)
    num_g1(i) = str2double(regexprep(samples_g1{i}, '\D', ''));
end

for i = 1:length(samples_g2)
    num_g2(i) = str2double(regexprep(samples_g2{i}, '\D', ''));
end

% Identifica os pares existentes
[num_pares, ia_g1, ia_g2] = intersect(num_g1, num_g2);

% Separa os dados
Xg1 = X(idx_g1,:);
Xg2 = X(idx_g2,:);

% Organiza os dois grupos na mesma ordem
Xg1 = Xg1(ia_g1,:);
Xg2 = Xg2(ia_g2,:);

% Número de pares
nPares = length(num_pares);

fprintf('Número de pares encontrados: %d\n', nPares);

%% Preparação dos resultados

Variable     = cell(numVars,1);
N_pairs      = NaN(numVars,1);
W_SW         = NaN(numVars,1);
P_SW         = NaN(numVars,1);
Test_used    = cell(numVars,1);
P_value      = NaN(numVars,1);
ES_type      = cell(numVars,1);
ES_value     = NaN(numVars,1);
ES_CI_low    = NaN(numVars,1);
ES_CI_high   = NaN(numVars,1);
Cohen_dz     = NaN(numVars,1);
RankBiserial = NaN(numVars,1);

% Correlação rank-biserial pareada (tamanho de efeito do Wilcoxon):
% (soma dos postos positivos - soma dos negativos) / soma dos postos.
% Positivo = grupo 1 maior que grupo 2.
rbFun = @(d) sum(tiedrank(abs(d(d ~= 0))) .* sign(d(d ~= 0))) / ...
             sum(tiedrank(abs(d(d ~= 0))));

%% Testes estatísticos
% Diferença dos pares -> Shapiro-Wilk -> t pareado ou Wilcoxon -> FDR

for i = 1:numVars

    Variable{i} = varNames{i};

    % Dados pareados do metabólito
    g1 = Xg1(:,i);
    g2 = Xg2(:,i);

    % Remove somente os pares que possuem NaN
    valid = ~isnan(g1) & ~isnan(g2);
    g1 = g1(valid);
    g2 = g2(valid);
    n  = length(g1);
    N_pairs(i) = n;

    % Diferença entre os pares
    diferenca = g1 - g2;

    % Verifica se existem dados suficientes
    if n < 3 || all(diferenca == diferenca(1))
        Test_used{i} = 'Insufficient data';
        ES_type{i}   = '';
        continue
    end

    % --------------------------------------------------------------------
    % Teste de Shapiro-Wilk nas diferenças (algoritmo de Royston, 1995)
    % Conferido contra scipy.stats.shapiro (mesmos valores de W e p).
    % --------------------------------------------------------------------
    xs = sort(diferenca);
    m  = norminv(((1:n)' - 3/8) / (n + 1/4));
    a  = zeros(n,1);

    if n == 3
        a(1) = -sqrt(0.5);
        a(3) =  sqrt(0.5);
    else
        c = m / sqrt(m' * m);
        u = 1 / sqrt(n);
        a(n) = polyval([-2.706056, 4.434685, -2.071190, -0.147981, 0.221157, c(n)], u);
        a(1) = -a(n);
        if n > 5
            a(n-1) = polyval([-3.582633, 5.682633, -1.752461, -0.293762, 0.042981, c(n-1)], u);
            a(2)   = -a(n-1);
            ct  = 3;
            phi = (m'*m - 2*m(n)^2 - 2*m(n-1)^2) / (1 - 2*a(n)^2 - 2*a(n-1)^2);
        else
            ct  = 2;
            phi = (m'*m - 2*m(n)^2) / (1 - 2*a(n)^2);
        end
        a(ct:n-ct+1) = m(ct:n-ct+1) / sqrt(phi);
    end

    xc = xs - mean(xs);
    W  = (a' * xs)^2 / (xc' * xc);

    if n == 3
        pSW = max(0, 6/pi * (asin(sqrt(W)) - asin(sqrt(3/4))));
    elseif n <= 11
        gam   = polyval([0.459, -2.273], n);
        mu    = polyval([-0.0006714, 0.025054, -0.39978, 0.54400], n);
        sigma = exp(polyval([-0.0020322, 0.062767, -0.77857, 1.38220], n));
        pSW   = 1 - normcdf((-log(gam - log(1 - W)) - mu) / sigma);
    else
        mu    = polyval([0.0038915, -0.083751, -0.31082, -1.5861], log(n));
        sigma = exp(polyval([0.0030302, -0.082676, -0.4803], log(n)));
        pSW   = 1 - normcdf((log(1 - W) - mu) / sigma);
    end

    W_SW(i) = W;
    P_SW(i) = pSW;

    % --------------------------------------------------------------------
    % Teste estatístico pareado
    % --------------------------------------------------------------------
    if pSW > 0.05
        % Diferenças aproximadamente normais
        [~, p] = ttest(g1, g2);
        Test_used{i} = 'Paired t-test';
    else
        % Diferenças não normais
        p = signrank(g1, g2);
        Test_used{i} = 'Wilcoxon signed-rank';
    end
    P_value(i) = p;

    % --------------------------------------------------------------------
    % Tamanho de efeito e IC 95% (bootstrap dos pares)
    % --------------------------------------------------------------------
    Cohen_dz(i)     = mean(diferenca) / std(diferenca);
    RankBiserial(i) = rbFun(diferenca);

    idxB = randi(n, n, nBoot);
    Db   = diferenca(idxB);                 % n x nBoot

    if strcmp(Test_used{i}, 'Paired t-test')
        ES_type{i}  = 'Cohen dz';
        ES_value(i) = Cohen_dz(i);
        esB = mean(Db, 1) ./ std(Db, 0, 1);
    else
        ES_type{i}  = 'Rank-biserial r';
        ES_value(i) = RankBiserial(i);
        esB = NaN(1, nBoot);
        for b = 1:nBoot
            esB(b) = rbFun(Db(:,b));
        end
    end

    esB = esB(isfinite(esB));
    if ~isempty(esB)
        ci = prctile(esB, [2.5 97.5]);
        ES_CI_low(i)  = ci(1);
        ES_CI_high(i) = ci(2);
    end

end

%% Correção de Benjamini-Hochberg (FDR)

Q_value = NaN(numVars,1);
v  = find(~isnan(P_value));
mT = numel(v);

if mT > 0
    [ps, ord] = sort(P_value(v));
    qs = ps .* mT ./ (1:mT)';
    qs = flipud(cummin(flipud(qs)));
    qs = min(qs, 1);
    Q_value(v(ord)) = qs;
end

% Significância (baseada no q-valor)
Significance = cell(numVars,1);

for i = 1:numVars
    q = Q_value(i);
    if isnan(q)
        Significance{i} = 'ns';
    elseif q < 0.001
        Significance{i} = '***';
    elseif q < 0.01
        Significance{i} = '**';
    elseif q < 0.05
        Significance{i} = '*';
    else
        Significance{i} = 'ns';
    end
end

sig_vars    = find(Q_value < 0.05);
nonsig_vars = find(~(Q_value < 0.05));

fprintf('\nSignificativos (q < 0,05): %d\n', numel(sig_vars));
fprintf('Não significativos:        %d\n', numel(nonsig_vars));
fprintf('Testes t pareados:         %d\n', sum(strcmp(Test_used, 'Paired t-test')));
fprintf('Testes de Wilcoxon:        %d\n', sum(strcmp(Test_used, 'Wilcoxon signed-rank')));

%% Figuras 1, 2 e 3 - Boxplots pareados
% Figura 1: todos os metabólitos
% Figura 2: somente significativos
% Figura 3: somente não significativos

listaFiguras = {1:numVars, sig_vars(:)', nonsig_vars(:)'};
nomesFiguras = {['boxplot_all_pareado_' rotuloVersao], ...
                ['boxplot_significativos_pareado_' rotuloVersao], ...
                ['boxplot_nao_significativos_pareado_' rotuloVersao]};

for f = 1:3

    idxVars = listaFiguras{f};
    nPlots  = numel(idxVars);

    if nPlots == 0
        fprintf('\nFigura %d não gerada (nenhum metabólito).\n', f);
        continue
    end

    % Poucos painéis (até 10): painéis grandes, até 5 por linha.
    % Muitos painéis: grade compacta com 8 colunas.
    if nPlots <= 10
        nCols  = min(5, nPlots);
        panelW = 7.0;  panelH = 6.0;                     % cm por painel
        padL = 1.2; padR = 0.3; padB = 0.9; padT = 0.9;  % margens (cm)
        fsTitle = 13;  fsAxis = 10;  fsSig = 11;
    else
        nCols  = 8;
        panelW = 4.5;  panelH = 4.0;
        padL = 0.8; padR = 0.15; padB = 0.6; padT = 0.6;
        fsTitle = 8;   fsAxis = 6.5; fsSig = 7;
    end
    nRows = ceil(nPlots / nCols);

    figW = nCols * panelW + 0.4;
    figH = nRows * panelH + 0.4;

    fig = figure('Color', 'w', 'Units', 'centimeters', ...
        'Position', [1 1 figW figH], 'InvertHardcopy', 'off');

    for k = 1:nPlots

        i = idxVars(k);

        % Posição do painel
        r = ceil(k / nCols);
        c = k - (r-1)*nCols;
        x0 = 0.2 + (c-1)*panelW + padL;
        y0 = figH - 0.2 - r*panelH + padB;
        ax = axes('Parent', fig, 'Units', 'normalized', ...
            'Position', [x0/figW, y0/figH, (panelW-padL-padR)/figW, (panelH-padB-padT)/figH]);

        g1 = Xg1(:,i);
        g2 = Xg2(:,i);

        % Mantém somente os pares completos
        valid = ~isnan(g1) & ~isnan(g2);
        g1 = g1(valid);
        g2 = g2(valid);

        data_box  = [g1; g2];
        grupo_box = [ones(length(g1),1);
                     2*ones(length(g2),1)];

        if isempty(data_box)
            title(ax, strrep(varNames{i}, '_', ' '), 'Interpreter', 'none');
            axis(ax, 'off');
            continue
        end

        axes(ax); %#ok<LAXES>
        boxplot(ax, data_box, grupo_box, ...
            'Labels', {labelGrupo1, labelGrupo2}, ...
            'Colors', corLinha, 'Symbol', '.', 'Widths', 0.6, 'Whisker', 1.5);

        hold(ax, 'on');

        % Preenche as caixas com as cores dos grupos
        hBox = findobj(ax, 'Tag', 'Box');
        for j = 1:numel(hBox)
            xd = get(hBox(j), 'XData');
            yd = get(hBox(j), 'YData');
            if mean(xd) < 1.5
                corCaixa = corGrupo1;
            else
                corCaixa = corGrupo2;
            end
            hp = patch(xd, yd, corCaixa, 'Parent', ax, 'EdgeColor', corLinha, 'LineWidth', 0.75);
            uistack(hp, 'bottom');
        end

        % Estilo das linhas
        set(findobj(ax, 'Tag', 'Box'),    'Color', corLinha, 'LineWidth', 0.75);
        set(findobj(ax, 'Tag', 'Median'), 'Color', corLinha, 'LineWidth', 1.8);
        set(findobj(ax, 'Tag', 'Upper Whisker'), 'LineStyle', '-', 'Color', corLinha, 'LineWidth', 0.75);
        set(findobj(ax, 'Tag', 'Lower Whisker'), 'LineStyle', '-', 'Color', corLinha, 'LineWidth', 0.75);
        set(findobj(ax, 'Tag', 'Upper Adjacent Value'), 'Visible', 'off');
        set(findobj(ax, 'Tag', 'Lower Adjacent Value'), 'Visible', 'off');
        set(findobj(ax, 'Tag', 'Outliers'), 'Marker', '.', 'MarkerEdgeColor', corLinha, 'MarkerSize', 10);

        % Barra de significância
        ymax = max(data_box);
        ymin = min(data_box);
        amplitude = ymax - ymin;
        if amplitude == 0
            amplitude = 1;
        end
        y_sig = ymax + 0.08*amplitude;

        line([1 2], [y_sig y_sig], 'Parent', ax, 'Color', 'k', 'LineWidth', 0.8);
        text(1.5, y_sig + 0.005*amplitude, Significance{i}, 'Parent', ax, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontSize', fsSig);

        % Eixos (sem grade, só eixo esquerdo e inferior)
        set(ax, 'Box', 'off', 'TickDir', 'out', 'TickLength', [0.015 0.015], ...
            'XGrid', 'off', 'YGrid', 'off', 'Color', 'w', ...
            'XColor', corLinha, 'YColor', corLinha, 'LineWidth', 0.75, ...
            'FontSize', fsAxis, ...
            'XLim', [0.4 2.6], 'YLim', [ymin - 0.06*amplitude, y_sig + 0.20*amplitude]);
        ylabel(ax, '');
        xlabel(ax, '');

        % Título em negrito, alinhado à esquerda
        t = title(ax, strrep(varNames{i}, '_', ' '), 'FontWeight', 'bold', ...
            'FontSize', fsTitle, 'Interpreter', 'none', 'Color', 'k');
        set(t, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'bottom', 'Position', [0 1.02 0]);

        hold(ax, 'off');

    end

    drawnow;

    % Salva em JPG 300 dpi no tamanho definido (independe do tamanho da tela)
    set(fig, 'PaperUnits', 'centimeters', 'PaperPosition', [0 0 figW figH], ...
        'PaperSize', [figW figH]);
    arquivoFig = fullfile(pastaSaida, [nomesFiguras{f} '.jpg']);
    try
        print(fig, arquivoFig, '-djpeg', '-r300');
        fprintf('Figura salva em: %s\n', arquivoFig);
    catch ME
        warning('Não foi possível salvar a figura %s.\nMotivo: %s', arquivoFig, ME.message);
    end

end

%% Exportação dos resultados

results = table( ...
    Variable, N_pairs, W_SW, P_SW, Test_used, P_value, Q_value, Significance, ...
    ES_type, ES_value, ES_CI_low, ES_CI_high, Cohen_dz, RankBiserial);

results.Properties.VariableNames = { ...
    'Metabolite', 'N_pairs', 'ShapiroWilk_W', 'ShapiroWilk_p', 'Test', ...
    'p_value', 'q_value_FDR', 'Significance_FDR', ...
    'Effect_size_type', 'Effect_size', 'ES_CI95_low', 'ES_CI95_high', ...
    'Cohen_dz', 'RankBiserial_r'};

nomeArquivo = ['results_metabolite_tests_pareados_' rotuloVersao '.xlsx'];
caminhoCompleto = fullfile(pastaSaida, nomeArquivo);

try
    writetable(results, caminhoCompleto);
    fprintf('\nAnálise concluída.\n');
    fprintf('Resultados salvos em: %s\n', caminhoCompleto);

catch ME

    warning('Não foi possível salvar em %s.\nMotivo: %s', ...
        caminhoCompleto, ME.message);
    fprintf(['\nVerifique se o arquivo está aberto no Excel ou se ', ...
        'você tem permissão de escrita na pasta.\n']);

    % Tenta salvar como CSV
    try
        caminhoCSV = fullfile(pastaSaida, ['results_metabolite_tests_pareados_' rotuloVersao '.csv']);
        writetable(results, caminhoCSV);
        fprintf('Resultados salvos como CSV em: %s\n', caminhoCSV);
    catch ME2
        warning('Também não foi possível salvar o CSV.\nMotivo: %s', ME2.message);
        fprintf('\nOs resultados estão disponíveis na variável "results" no Workspace.\n');
    end

end