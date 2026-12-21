% ANALYTICAL CHEMISTRY, METABOLOMICS, AND CHEMOMETRICS (LAMEQUI GROUP)
% PROFESSOR: DR. MURILO SOUZA
% MASTER STUDENT: NADYA
%
% Rotina revisada - Casca seca vs. liofilizada
% Fluxo:
% 1) Ler tabela exportada do MS-DIAL
% 2) Criar matriz X: features x amostras
% 3) Filtrar features por presença, branco e QC
% 4) Remover features curadas manualmente
% 5) Remover amostras, recriando todas as mascaras
% 6) Aplicar LOWESS usando QCs
% 7) Corrigir efeito inter-batch
% 8) Normalizar por TPA
% 9) PCA com biológicas + QCs
% 10) PCA e PLS-DA com classes A e B

%% ========================================================================
% 0. CONFIG. INICIAIS
% ========================================================================

clear all; close all; clc;

% ------------------------------------------------------------------------
% ATENÇÃO: ajuste os caminhos abaixo antes de rodar.
% ------------------------------------------------------------------------

basePath        = 'C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Artigo_cascas\Tratamento_Murilo';
msdialFile      = 'Area_0_20265261350.txt';
injOrderFile    = 'Ordem analítica-cascas.xlsx';
injOrderSheet   = 'Planilha1';

pretratPath     = 'C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Funçoes\Tutorial-PLS-DA-Quimiometria-master';
pcaGuiPath      = 'C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Funçoes\pca_toolbox\pca_toolbox_1.5';
classGuiPath    = 'C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Funçoes\classification_toolbox_6.0\classification_toolbox_6.0';
bootstrapPath   = 'C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Funçoes\PLSDA boots\cluster-toolbox-v2.0-master\cluster-toolbox-v2.0-master\cluster_toolbox';

% ------------------------------------------------------------------------
% tabela exportada pelo MS-DIAL.
% Ajustar se a estrutura do arquivo mudar.
% ------------------------------------------------------------------------

featureRows = 6:556;
sampleCols  = 29:145;

sampleNameRow = 5;
classRow      = 1;
fileTypeRow   = 2;

featureCol = 5;
massCol    = 4;
rtCol      = 2;

% ------------------------------------------------------------------------
% Curadoria manual
% IMPORTANTE:
% - rowsToRemove_curated deve se referir a  matriz após filtragem inicial.
% - colsToRemove deve se referir a matriz de amostras original após leitura.
% ------------------------------------------------------------------------

rowsToRemove_curated = [ ...
    2 8 21 27 28 46 52 58 59 60 72 74 79 83 87 88 89 91 92 ...
    95 96 99 101 102 103 109 113 114 120 123 134 142 147 162 ...
    163 166 169 172 178 180 181 189 203 205 206 209 214 222 ...
    228 230 231 234 237 238 240 243 244 245 246 247 248 249 ...
    250 251 252 253 254 255 256 257 260 262 263 264 265 266 ...
    269 270 271 272 274 275 277 279 281 282 283 286 287 289];

colsToRemove = [1 5 6 26 43 87 99 100 28 31 37 46 44 39 35 33 30 27 13 11 4 95 98 102 103 104 70 71 62 61 60 56 54 76 2 105 101 111 97];

% Se quiser uma segunda curadoria após TPA, deixe aqui.
% Recomendo evitar segunda curadoria depois da correção, pois pode
% desalinhaar X_tpa, features, mass e rt se não for controlada.
rowsToRemove_afterTPA = [];

% Parametros dos filtros
presenceCutoffBio = 0.70;
presenceCutoffQC  = 0.50;
blankFactor       = 3;
defaultThreshold  = 100;

% LOWESS
lowessSpan = 0.40;

%% ========================================================================
% 1. LEITURA DA TABELA DO MS-DIAL
% ========================================================================

cd(basePath);
T = readtable(msdialFile, 'Delimiter', '\t');

% Matriz bruta: features x amostras
Xraw = T{featureRows, sampleCols};
X = localCellToDouble(Xraw);

% Nomes das amostras
SamplesName = T{sampleNameRow, sampleCols};
SamplesName = localToCellstrRow(SamplesName);

% Classe numerica ou identificador exportado pelo MS-DIAL
classRaw = T{classRow, sampleCols};
class = localCellToDouble(classRaw);
class = class(:)';

% Tipo de arquivo: Sample, Blank etc.
fileType = T{fileTypeRow, sampleCols};
fileType = localToCellstrRow(fileType);

% Metadados das features
features = T{featureRows, featureCol};
features = localToCellstrColumn(features);

mass = T{featureRows, massCol};
rt   = T{featureRows, rtCol};

mass = localCellToDouble(mass);
rt   = localCellToDouble(rt);

fprintf('\nArquivo MS-DIAL lido com sucesso.\n');
fprintf('Matriz inicial: %d features x %d amostras\n', size(X,1), size(X,2));

%% ========================================================================
% 2. CRIAR MÁSCARAS INICIAIS
% ========================================================================

[blankMask, qcMask, classA_mask, classB_mask] = localCreateMasks(SamplesName, fileType);

localCheckAlignment(X, SamplesName, qcMask, classA_mask, classB_mask, blankMask, ...
    'Apos leitura inicial');

fprintf('\nResumo inicial das amostras:\n');
fprintf('Classe A: %d\n', sum(classA_mask));
fprintf('Classe B: %d\n', sum(classB_mask));
fprintf('QC:       %d\n', sum(qcMask));
fprintf('Blank:    %d\n', sum(blankMask));

%% ========================================================================
% 3. FILTRAGEM INICIAL DE FEATURES
% ========================================================================

classA  = X(:, classA_mask);
classB  = X(:, classB_mask);
X_QC    = X(:, qcMask);
X_blank = X(:, blankMask);

% Proteção para ausencia de brancos
if isempty(X_blank)
    error('Nenhum branco foi identificado. Verifique fileType ou nomes das amostras.');
end

blankMean = nanmean(X_blank, 2);

presenceThreshold = blankFactor * blankMean;
presenceThreshold(presenceThreshold == 0 | isnan(presenceThreshold)) = defaultThreshold;

presenceA = sum(classA > repmat(presenceThreshold, 1, size(classA,2)), 2) ./ size(classA,2);
presenceB = sum(classB > repmat(presenceThreshold, 1, size(classB,2)), 2) ./ size(classB,2);

keep_presence = (presenceA >= presenceCutoffBio) | (presenceB >= presenceCutoffBio);

sampleMean = nanmean([classA classB], 2);
keep_blank = sampleMean > blankFactor * blankMean;

presenceQC = sum(X_QC > repmat(presenceThreshold, 1, size(X_QC,2)), 2) ./ size(X_QC,2);
keep_qc = presenceQC >= presenceCutoffQC;

keep = keep_presence & keep_blank & keep_qc;

X_filtered        = X(keep, :);
features_filtered = features(keep);
mass_filtered     = mass(keep);
rt_filtered       = rt(keep);

fprintf('\nResumo da filtragem inicial:\n');
fprintf('Features originais:               %d\n', size(X,1));
fprintf('Aprovadas no filtro de presenÃ§a:  %d\n', sum(keep_presence));
fprintf('Aprovadas no filtro de branco:    %d\n', sum(keep_blank));
fprintf('Aprovadas no filtro de QC:        %d\n', sum(keep_qc));
fprintf('Features apos todos os filtros:   %d\n', size(X_filtered,1));

%% ========================================================================
% 4. CURADORIA MANUAL DE FEATURES
% ========================================================================

rowsToRemove_curated = unique(rowsToRemove_curated);
rowsToRemove_curated(rowsToRemove_curated < 1) = [];
rowsToRemove_curated(rowsToRemove_curated > size(X_filtered,1)) = [];

if ~isempty(rowsToRemove_curated)
    X_filtered(rowsToRemove_curated, :) = [];
    features_filtered(rowsToRemove_curated) = [];
    mass_filtered(rowsToRemove_curated) = [];
    rt_filtered(rowsToRemove_curated) = [];
end

fprintf('\nApos curadoria manual de features: %d features\n', size(X_filtered,1));

%% ========================================================================
% 5. REMOÇÃO DE AMOSTRAS E RECRIAÇÃO DAS MÁSCARAS
% ========================================================================

colsToRemove = unique(colsToRemove);
colsToRemove(colsToRemove < 1) = [];
colsToRemove(colsToRemove > size(X_filtered,2)) = [];

if ~isempty(colsToRemove)
    fprintf('\nAmostras removidas manualmente:\n');
    disp(SamplesName(colsToRemove)');

    X_filtered(:, colsToRemove) = [];
    SamplesName(colsToRemove) = [];
    class(colsToRemove) = [];
    fileType(colsToRemove) = [];
end

% Recriar máscaras depois da remoção.
% Este é o ponto crítico que evita erro no LOWESS.
[blankMask, qcMask, classA_mask, classB_mask] = localCreateMasks(SamplesName, fileType);

localCheckAlignment(X_filtered, SamplesName, qcMask, classA_mask, classB_mask, blankMask, ...
    'Apos remocao de amostras');

fprintf('\nResumo apos remocao de amostras:\n');
fprintf('Matriz:   %d features x %d amostras\n', size(X_filtered,1), size(X_filtered,2));
fprintf('Classe A: %d\n', sum(classA_mask));
fprintf('Classe B: %d\n', sum(classB_mask));
fprintf('QC:       %d\n', sum(qcMask));
fprintf('Blank:    %d\n', sum(blankMask));

%% ========================================================================
% 6. LEITURA DA ORDEM ANALíTICA E MATCH COM AS AMOSTRAS
% ========================================================================

cd(basePath);

injTable = readtable(injOrderFile, 'Sheet', injOrderSheet);
injTable.Properties.VariableNames = matlab.lang.makeValidName(injTable.Properties.VariableNames);

requiredColumns = {'Nome', 'Ordem', 'Batch'};
for c = 1:numel(requiredColumns)
    if ~ismember(requiredColumns{c}, injTable.Properties.VariableNames)
        disp('Colunas encontradas no arquivo de ordem analÃ­tica:');
        disp(injTable.Properties.VariableNames');
        error(['Coluna obrigatÃ³ria ausente: ' requiredColumns{c}]);
    end
end

excelNames  = localToCellstrColumn(injTable.Nome);
injOrderAll = localVectorToDouble(injTable.Ordem);
batchAll    = localVectorToDouble(injTable.Batch);

[tf, loc] = ismember(SamplesName(:), excelNames(:));

if ~all(tf)
    disp('Amostras nao encontradas no arquivo de ordem analitica:');
    disp(SamplesName(~tf)');
    error('Erro de correspondencia: algumas amostras nao foram encontradas na ordem analitica.');
end

injOrder = injOrderAll(loc);
batchID  = batchAll(loc);

injOrder = double(injOrder(:)');
batchID  = double(batchID(:)');

fprintf('\nOrdem analitica pareada com sucesso.\n');

%% ========================================================================
% 7. MATRIZ PARA LOWESS: BIOLOGICAS + QCs
% ========================================================================

bioQCmask = classA_mask | classB_mask | qcMask;
bioQCmask = bioQCmask(:)';

X_lowess_input     = X_filtered(:, bioQCmask);
SamplesName_lowess = SamplesName(bioQCmask);
injOrder_lowess    = injOrder(bioQCmask);
batchID_lowess     = batchID(bioQCmask);
qcMask_lowess      = qcMask(bioQCmask);

% Remover amostras sem ordem ou batch
validMask = ~isnan(batchID_lowess) & ~isnan(injOrder_lowess);

X_lowess_input     = X_lowess_input(:, validMask);
SamplesName_lowess = SamplesName_lowess(validMask);
injOrder_lowess    = injOrder_lowess(validMask);
batchID_lowess     = batchID_lowess(validMask);
qcMask_lowess      = qcMask_lowess(validMask);

% Ordenar por batch e ordem de injeçao
nLowess = numel(SamplesName_lowess);

sortTable = table((1:nLowess)', batchID_lowess', injOrder_lowess', ...
    'VariableNames', {'OrigIdx', 'Batch', 'Order'});

sortTable = sortrows(sortTable, {'Batch', 'Order'});
ord = sortTable.OrigIdx';

X_lowess_input     = X_lowess_input(:, ord);
SamplesName_lowess = SamplesName_lowess(ord);
injOrder_lowess    = injOrder_lowess(ord);
batchID_lowess     = batchID_lowess(ord);
qcMask_lowess      = qcMask_lowess(ord);

globalOrder = 1:numel(SamplesName_lowess);

localCheckAlignment(X_lowess_input, SamplesName_lowess, qcMask_lowess, ...
    false(1,numel(SamplesName_lowess)), false(1,numel(SamplesName_lowess)), ...
    false(1,numel(SamplesName_lowess)), 'Antes do LOWESS');

fprintf('\nMatriz para LOWESS: %d features x %d injeções biologicas/QC\n', ...
    size(X_lowess_input,1), size(X_lowess_input,2));
fprintf('Numero de QCs usados no LOWESS: %d\n', sum(qcMask_lowess));

%% ========================================================================
% 8. CORREÇAO LOWESS BASEADA EM QCs (INTER-BATCH)
% ========================================================================

X_lowess = X_lowess_input;
X_fit    = nan(size(X_lowess_input));

for i = 1:size(X_lowess_input, 1)

    y_all = X_lowess_input(i, :);

    x_qc = globalOrder(qcMask_lowess);
    y_qc = X_lowess_input(i, qcMask_lowess);

    validQC = ~isnan(y_qc) & y_qc > 0;

    if sum(validQC) >= 3

        x_qc_valid = x_qc(validQC);
        y_qc_valid = y_qc(validQC);

        [x_qc_valid, sortIdx] = sort(x_qc_valid);
        y_qc_valid = y_qc_valid(sortIdx);

        y_fit_qc = smooth(x_qc_valid, y_qc_valid, lowessSpan, 'loess');
        y_fit_all = interp1(x_qc_valid, y_fit_qc, globalOrder, 'linear', 'extrap');

        minFit = 0.1 * nanmedian(y_qc_valid);
        y_fit_all(y_fit_all < minFit) = minFit;

        qc_ref = nanmedian(y_qc_valid);

        X_lowess(i, :) = (y_all ./ y_fit_all) * qc_ref;
        X_fit(i, :) = y_fit_all;

    elseif sum(validQC) == 2

        x_qc_valid = x_qc(validQC);
        y_qc_valid = y_qc(validQC);

        [x_qc_valid, sortIdx] = sort(x_qc_valid);
        y_qc_valid = y_qc_valid(sortIdx);

        y_fit_all = interp1(x_qc_valid, y_qc_valid, globalOrder, 'linear', 'extrap');

        minFit = 0.1 * nanmedian(y_qc_valid);
        y_fit_all(y_fit_all < minFit) = minFit;

        qc_ref = nanmedian(y_qc_valid);

        X_lowess(i, :) = (y_all ./ y_fit_all) * qc_ref;
        X_fit(i, :) = y_fit_all;

    else

        X_lowess(i, :) = y_all;
        X_fit(i, :) = nan;

    end
end

fprintf('\nCorreção LOWESS baseada em QCs conclui­da.\n');

correctionOrderTable = table(SamplesName_lowess', batchID_lowess', ...
    injOrder_lowess', globalOrder', qcMask_lowess', ...
    'VariableNames', {'Sample', 'Batch', 'OriginalOrder', 'GlobalOrder', 'IsQC'});

disp('Ordem final usada no LOWESS:');
disp(correctionOrderTable);

%% ========================================================================
% 9. CORREÇÃO INTRA-BATCH APÓS LOWESS
% ========================================================================

X_interbatch = X_lowess;

qcMask_lowess  = qcMask_lowess(:)';
batchID_lowess = batchID_lowess(:)';

validBatchMask = ~isnan(batchID_lowess);
uniqueBatches = unique(batchID_lowess(validBatchMask));

for i = 1:size(X_lowess, 1)

    qc_feature = X_lowess(i, qcMask_lowess);
    validQC = ~isnan(qc_feature) & qc_feature > 0;

    if sum(validQC) >= 2

        qc_feature_valid = qc_feature(validQC);
        global_ref = nanmedian(qc_feature_valid);

        for k = 1:numel(uniqueBatches)

            b = uniqueBatches(k);
            batchMask = (batchID_lowess == b);

            if sum(batchMask) == 0
                continue
            end

            qcBatchMask = qcMask_lowess & batchMask;

            qc_batch_values = X_lowess(i, qcBatchMask);
            qc_batch_values = qc_batch_values(~isnan(qc_batch_values) & qc_batch_values > 0);

            if ~isempty(qc_batch_values)

                batch_ref = nanmedian(qc_batch_values);

                if batch_ref > 0

                    correctionFactor = global_ref / batch_ref;

                    % Proteção opcional contra fatores extremos:
                    % correctionFactor = max(min(correctionFactor, 5), 0.2);

                    X_interbatch(i, batchMask) = X_lowess(i, batchMask) * correctionFactor;

                end
            end
        end
    end
end

fprintf('\nCorreção intra-batch concluí­da.\n');

diff_matrix = X_interbatch - X_lowess;
fprintf('Diferença máxima LOWESS vs intra-batch: %.6g\n', max(abs(diff_matrix(:))));
fprintf('Diferença média LOWESS vs intra-batch: %.6g\n', nanmean(abs(diff_matrix(:))));

%% ========================================================================
% 10. NORMALIZAÇÃO POR TPA
% ========================================================================

TPA = nansum(X_interbatch, 1);
TPA(TPA == 0 | isnan(TPA)) = eps;

X_tpa = bsxfun(@rdivide, X_interbatch, TPA);

fprintf('\nNormalizaçãopor TPA concluí­da.\n');
fprintf('Soma mínima apos TPA: %.6f\n', min(nansum(X_tpa,1)));
fprintf('Soma máxima apos TPA: %.6f\n', max(nansum(X_tpa,1)));


%% ========================================================================
% 11. DIAGNÓSTICOS DE QC
% ========================================================================

featureExample = 1;

if featureExample <= size(X_lowess_input,1)

    qc_values_before = X_lowess_input(featureExample, qcMask_lowess);
    qc_values_after  = X_lowess(featureExample, qcMask_lowess);

    fprintf('\nDiagnostico da feature %d:\n', featureExample);
    fprintf('STD dos QCs antes do LOWESS: %.6g\n', std(qc_values_before));
    fprintf('STD dos QCs apos LOWESS:    %.6g\n', std(qc_values_after));

    figure;
    plot(globalOrder(qcMask_lowess), X_lowess_input(featureExample, qcMask_lowess), 'o');
    hold on;
    plot(globalOrder, X_fit(featureExample,:), '-');
    xlabel('Global injection order');
    ylabel('Intensity');
    title('QC-based LOWESS correction');
end

qcMeanBefore = nanmean(X_lowess_input(:, qcMask_lowess), 2);
qcStdBefore  = nanstd(X_lowess_input(:, qcMask_lowess), 0, 2);
qcRsdBefore  = 100 * qcStdBefore ./ qcMeanBefore;

qcMeanAfter = nanmean(X_lowess(:, qcMask_lowess), 2);
qcStdAfter  = nanstd(X_lowess(:, qcMask_lowess), 0, 2);
qcRsdAfter  = 100 * qcStdAfter ./ qcMeanAfter;

qcMeanTPA = nanmean(X_tpa(:, qcMask_lowess), 2);
qcStdTPA  = nanstd(X_tpa(:, qcMask_lowess), 0, 2);
qcRsdTPA  = 100 * qcStdTPA ./ qcMeanTPA;

fprintf('\nQC RSD mediano antes do LOWESS: %.2f %%\n', nanmedian(qcRsdBefore));
fprintf('QC RSD mediano apos LOWESS:  %.2f %%\n', nanmedian(qcRsdAfter));
fprintf('QC RSD mediano apos TPA:     %.2f %%\n', nanmedian(qcRsdTPA));

%% ========================================================================
% 12. FEATURES COM QC RSD > 30% E MATRIZ CURADA APÓS TPA
% ========================================================================

rsdLimit = 30;

% Evitar valores infinitos
qcRsdTPA(isinf(qcRsdTPA)) = NaN;

% Features ruins: QC RSD acima do limite
badFeatureMask = qcRsdTPA > rsdLimit;
badFeatureIdx  = find(badFeatureMask);
badFeatureIdx_col = badFeatureIdx(:);

% Features boas: QC RSD menor ou igual ao limite ou NaN
% Se quiser remover também NaN, troque por:
% goodFeatureMask = qcRsdTPA <= rsdLimit;
goodFeatureMask = ~badFeatureMask;

fprintf('\nFeatures com QC RSD > %.1f %% apos TPA: %d\n', ...
    rsdLimit, numel(badFeatureIdx));

badQC_RSD_Table = table( ...
    badFeatureIdx_col, ...
    features_filtered(badFeatureIdx_col), ...
    mass_filtered(badFeatureIdx_col), ...
    rt_filtered(badFeatureIdx_col), ...
    qcRsdBefore(badFeatureIdx_col), ...
    qcRsdAfter(badFeatureIdx_col), ...
    qcRsdTPA(badFeatureIdx_col), ...
    'VariableNames', {'FeatureIndex_CurrentMatrix', 'FeatureName', 'Mass', 'RT', ...
    'RSD_Before_LOWESS', 'RSD_After_LOWESS', 'RSD_After_TPA'});

disp(badQC_RSD_Table)

nFeaturesCurrent = size(X_tpa,1);
nFeaturesRemoved = numel(badFeatureIdx);
nFeaturesRemaining = sum(goodFeatureMask);

fprintf('\n=====================================================\n');
fprintf('Features atuais: %d\n', nFeaturesCurrent);
fprintf('Features removidas (QC RSD > %.1f%%): %d\n', rsdLimit, nFeaturesRemoved);
fprintf('Features restantes na matriz curada: %d\n', nFeaturesRemaining);
fprintf('=====================================================\n');

%% Gerar novas matrizes sem as features com QC RSD > 30%

X_tpa_curated          = X_tpa(goodFeatureMask, :);
X_interbatch_curated   = X_interbatch(goodFeatureMask, :);
X_lowess_curated       = X_lowess(goodFeatureMask, :);
X_lowess_input_curated = X_lowess_input(goodFeatureMask, :);

features_curated = features_filtered(goodFeatureMask);
mass_curated     = mass_filtered(goodFeatureMask);
rt_curated       = rt_filtered(goodFeatureMask);

qcRsdBefore_curated = qcRsdBefore(goodFeatureMask);
qcRsdAfter_curated  = qcRsdAfter(goodFeatureMask);
qcRsdTPA_curated    = qcRsdTPA(goodFeatureMask);

fprintf('\nNova matriz X_tpa_curated criada: %d features x %d amostras\n', ...
    size(X_tpa_curated,1), size(X_tpa_curated,2));

%% ========================================================================
% 13. PCA: BIOLÓGICAS + QCs APÓS CURADORIA POR QC RSD
% ========================================================================

X_pca_all = double(X_tpa_curated');

sample_names_pca_all = cellstr(SamplesName_lowess(:));
feature_names_pca_all = features_curated(:);

nSamplesAll = numel(sample_names_pca_all);
group_pca_all = nan(nSamplesAll, 1);

for i = 1:nSamplesAll

    name = sample_names_pca_all{i};

    if qcMask_lowess(i)
        group_pca_all(i) = 3; % QC
    elseif strncmpi(name, 'A', 1)
        group_pca_all(i) = 1; % Classe A
    elseif strncmpi(name, 'B', 1)
        group_pca_all(i) = 2; % Classe B
    end
end

fprintf('\nPCA geral apos curadoria QC RSD: %d amostras x %d features\n', ...
    size(X_pca_all,1), size(X_pca_all,2));
fprintf('Nomes de amostras: %d\n', numel(sample_names_pca_all));
fprintf('Features:          %d\n', numel(feature_names_pca_all));
fprintf('Grupos PCA:         %d\n', numel(group_pca_all));

cd(pretratPath);
[Xauto_all, ~] = pretrat(X_pca_all, [], {'auto'});

cd(pcaGuiPath);
pca_gui;

%% ========================================================================
% 14. PCA PARA AVALIAR EFEITO DE BATCH APÓS CURADORIA POR QC RSD
% ========================================================================
% Objetivo:
% Avaliar se ainda existe efeito de batch após:
% LOWESS + inter-batch + TPA + curadoria por QC RSD.
%
% Importante:
% Para PCA exploratória de batch, NÃO usar Xcal_auto nem Xtest_auto.
% Aqui o autoscaling é calculado novamente usando a matriz completa
% específica desta PCA.

%% ------------------------------------------------------------------------
% 14.1 PCA DE BATCH COM BIOLÓGICAS + QCs
% ------------------------------------------------------------------------
X_batch_all = double(X_tpa_curated');

sample_names_batch_all = cellstr(SamplesName_lowess(:));
feature_names_batch_all = features_curated(:);
y_batch_all = batchID_lowess(:);

% Checagens de alinhamento
if size(X_batch_all,1) ~= numel(sample_names_batch_all)
    error('Erro: X_batch_all e sample_names_batch_all estão desalinhados.');
end

if size(X_batch_all,1) ~= numel(y_batch_all)
    error('Erro: X_batch_all e y_batch_all estão desalinhados.');
end

% Rótulos dos batches
batch_labels_all = cell(numel(y_batch_all),1);

for i = 1:numel(y_batch_all)

    if isnan(y_batch_all(i))
        batch_labels_all{i} = 'UnknownBatch';
    else
        batch_labels_all{i} = ['Batch' num2str(y_batch_all(i))];
    end

end

fprintf('\nPCA batch com biologicas + QCs apos curadoria QC RSD:\n');
fprintf('Matriz:          %d amostras/QCs x %d features\n', ...
    size(X_batch_all,1), size(X_batch_all,2));
fprintf('Nomes amostras:  %d\n', numel(sample_names_batch_all));
fprintf('Valores batch:   %d\n', numel(y_batch_all));
fprintf('Features:        %d\n', numel(feature_names_batch_all));

disp('Resumo dos batches - biologicas + QCs:')
disp(table(sample_names_batch_all, y_batch_all, batch_labels_all, ...
    'VariableNames', {'Sample', 'BatchNum', 'BatchLabel'}));

% Autoscaling próprio desta PCA
cd(pretratPath);
[Xauto_batch_all, ~] = pretrat(X_batch_all, [], {'auto'});

% Rodar PCA GUI
cd(pcaGuiPath);
pca_gui;


%% ------------------------------------------------------------------------
% 14.2 PCA DE BATCH SOMENTE COM AMOSTRAS BIOLÓGICAS
% ------------------------------------------------------------------------

% Remover QCs
bioMask_batch = ~qcMask_lowess(:)';

% Garantir que só amostras A e B entrem
bioMask_batch = bioMask_batch & ...
    (strncmpi(SamplesName_lowess, 'A', 1) | strncmpi(SamplesName_lowess, 'B', 1));

X_batch_bio = double(X_tpa_curated(:, bioMask_batch)');

sample_names_batch_bio = cellstr(SamplesName_lowess(bioMask_batch)');
feature_names_batch_bio = features_curated(:);
y_batch_bio = batchID_lowess(bioMask_batch)';

% Checagens de alinhamento
if size(X_batch_bio,1) ~= numel(sample_names_batch_bio)
    error('Erro: X_batch_bio e sample_names_batch_bio estão desalinhados.');
end

if size(X_batch_bio,1) ~= numel(y_batch_bio)
    error('Erro: X_batch_bio e y_batch_bio estão desalinhados.');
end

% Rótulos dos batches
batch_labels_bio = cell(numel(y_batch_bio),1);

for i = 1:numel(y_batch_bio)

    if isnan(y_batch_bio(i))
        batch_labels_bio{i} = 'UnknownBatch';
    else
        batch_labels_bio{i} = ['Batch' num2str(y_batch_bio(i))];
    end

end

fprintf('\nPCA batch somente com amostras biologicas apos curadoria QC RSD:\n');
fprintf('Matriz:          %d amostras biologicas x %d features\n', ...
    size(X_batch_bio,1), size(X_batch_bio,2));
fprintf('Nomes amostras:  %d\n', numel(sample_names_batch_bio));
fprintf('Valores batch:   %d\n', numel(y_batch_bio));
fprintf('Features:        %d\n', numel(feature_names_batch_bio));

disp('Resumo dos batches - somente biologicas:')
disp(table(sample_names_batch_bio, y_batch_bio, batch_labels_bio, ...
    'VariableNames', {'Sample', 'BatchNum', 'BatchLabel'}));

% Autoscaling próprio desta PCA
cd(pretratPath);
[Xauto_batch_bio, ~] = pretrat(X_batch_bio, [], {'auto'});

% Rodar PCA GUI
cd(pcaGuiPath);
pca_gui;

%% ========================================================================
% 15. PCA SOMENTE COM AMOSTRAS BIOLÓGICAS APÓS CURADORIA POR QC RSD
% ========================================================================
% Remover QCs e manter apenas classes A e B
bioMask_only = ~qcMask_lowess(:)' & ...
    (strncmpi(SamplesName_lowess, 'A', 1) | strncmpi(SamplesName_lowess, 'B', 1));

% Matriz somente com amostras biológicas
X_pca_bio = double(X_tpa_curated(:, bioMask_only)');

sample_names_pca_bio = cellstr(SamplesName_lowess(bioMask_only)');
feature_names_pca_bio = features_curated(:);

% Vetor de classes biológicas
y_pca_bio = nan(numel(sample_names_pca_bio), 1);

for i = 1:numel(sample_names_pca_bio)

    name = sample_names_pca_bio{i};

    if strncmpi(name, 'A', 1)
        y_pca_bio(i) = 1;
    elseif strncmpi(name, 'B', 1)
        y_pca_bio(i) = 2;
    end

end

% Checagens
if size(X_pca_bio,1) ~= numel(sample_names_pca_bio)
    error('Erro: X_pca_bio e sample_names_pca_bio desalinhados.');
end

if size(X_pca_bio,1) ~= numel(y_pca_bio)
    error('Erro: X_pca_bio e y_pca_bio desalinhados.');
end

fprintf('\nPCA somente com amostras biologicas:\n');
fprintf('Matriz:   %d amostras biologicas x %d features\n', ...
    size(X_pca_bio,1), size(X_pca_bio,2));
fprintf('Amostras: %d\n', numel(sample_names_pca_bio));
fprintf('Features: %d\n', numel(feature_names_pca_bio));
fprintf('Classe A: %d\n', sum(y_pca_bio == 1));
fprintf('Classe B: %d\n', sum(y_pca_bio == 2));

% Autoscaling
cd(pretratPath);
[Xauto_bio, ~] = pretrat(X_pca_bio, [], {'auto'});

% PCA GUI
cd(pcaGuiPath);
pca_gui;

%% ========================================================================
% 16. PREPARAR DADOS PARA PLS-DA APÓS CURADORIA POR QC RSD
% ========================================================================
% Usar a matriz somente com amostras biológicas:
% X_pca_bio          = amostras biológicas x features
% y_pca_bio          = classes biológicas: 1 = A; 2 = B
% sample_names_pca_bio = nomes das amostras biológicas

X_plsda = X_pca_bio;
y_plsda = y_pca_bio;
sample_names_plsda = sample_names_pca_bio;

% Checagens de segurança
if size(X_plsda,1) ~= numel(y_plsda)
    error('Erro: X_plsda e y_plsda estão desalinhados.');
end

if size(X_plsda,1) ~= numel(sample_names_plsda)
    error('Erro: X_plsda e sample_names_plsda estão desalinhados.');
end

% Separar classes
Xclass1 = X_plsda(y_plsda == 1, :);
Xclass2 = X_plsda(y_plsda == 2, :);

y1 = y_plsda(y_plsda == 1);
y2 = y_plsda(y_plsda == 2);

names1 = sample_names_plsda(y_plsda == 1);
names2 = sample_names_plsda(y_plsda == 2);

fprintf('\nPreparação PLS-DA:\n');
fprintf('Classe A: %d amostras\n', size(Xclass1,1));
fprintf('Classe B: %d amostras\n', size(Xclass2,1));
fprintf('Features: %d\n', size(X_plsda,2));

%% Separação calibração/teste por KS dentro de cada classe

cd(pretratPath);

[objects1, Xcal1, Xtest1, ycal1, ytest1] = ...
    caltestda(Xclass1, y1, 70, 'k', [], {'none'});

[objects2, Xcal2, Xtest2, ycal2, ytest2] = ...
    caltestda(Xclass2, y2, 70, 'k', [], {'none'});

%% Recuperar nomes das amostras após KS

idxcal1  = ismember(Xclass1, Xcal1, 'rows');
idxtest1 = ismember(Xclass1, Xtest1, 'rows');

idxcal2  = ismember(Xclass2, Xcal2, 'rows');
idxtest2 = ismember(Xclass2, Xtest2, 'rows');

names_cal1  = names1(idxcal1);
names_test1 = names1(idxtest1);

names_cal2  = names2(idxcal2);
names_test2 = names2(idxtest2);

%% Conjuntos finais

Xcal  = [Xcal1; Xcal2];
ycal  = [ycal1; ycal2];

Xtest = [Xtest1; Xtest2];
ytest = [ytest1; ytest2];

sample_names_cal  = [names_cal1; names_cal2];
sample_names_test = [names_test1; names_test2];

% Checagens finais
if size(Xcal,1) ~= numel(ycal)
    error('Erro: Xcal e ycal desalinhados.');
end

if size(Xtest,1) ~= numel(ytest)
    error('Erro: Xtest e ytest desalinhados.');
end

fprintf('\nAmostras de calibração:\n');
disp(table(sample_names_cal, ycal));

fprintf('\nAmostras de teste:\n');
disp(table(sample_names_test, ytest));

fprintf('\nResumo da divisão:\n');
fprintf('Calibração: %d amostras\n', size(Xcal,1));
fprintf('Teste:      %d amostras\n', size(Xtest,1));
fprintf('Features:   %d\n', size(Xcal,2));

%% ========================================================================
% 17. AUTOSCALING APÓS KS
% ========================================================================

% Calcular média e desvio apenas no conjunto de calibração
mean_cal = mean(Xcal, 1);
std_cal  = std(Xcal, 0, 1);

std_cal(std_cal == 0 | isnan(std_cal)) = 1;

% Aplicar os mesmos parâmetros em calibração e teste
Xcal_auto  = bsxfun(@rdivide, bsxfun(@minus, Xcal,  mean_cal), std_cal);
Xtest_auto = bsxfun(@rdivide, bsxfun(@minus, Xtest, mean_cal), std_cal);

fprintf('\nAutoscaling aplicado com parâmetros calculados somente no conjunto de calibração.\n');

%% ========================================================================
% 18. PLS-DA
% ========================================================================

cd(classGuiPath);

% Use no class_gui:
% Xcal_auto = matriz de calibração
% ycal      = classes de calibração
% Xtest_auto = matriz de teste
% ytest       = classes de teste

class_gui;

%% ========================================================================
% 19. BOOTSTRAP PLS-DA
% ========================================================================

cd(bootstrapPath);

Xtotal = [Xcal_auto; Xtest_auto];
ytotal = [ycal; ytest];
sample_names_total = [sample_names_cal; sample_names_test];

nLV = 7;
nBoot = 1000;

% Rodar somente depois de definir o número correto de LVs
output = plsda_boots(Xtotal, ytotal, 1:size(Xtotal,1), nLV, nBoot, 1);

fprintf('\nDados preparados para PLS-DA e bootstrap.\n');











