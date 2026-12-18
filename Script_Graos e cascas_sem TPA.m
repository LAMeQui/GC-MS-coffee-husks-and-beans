% Clear workspace, close figures, and clear command window
clear all; close all; clc

% Load the aligned data table exported from MS-DIAL
cd('C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Artigo_graos e cascas')
T = readtable('Area_0_2026722142.txt', 'Delimiter', '\t');

%% ========================================================================
% 0. CONFIG. INICIAIS
% ========================================================================

clear all; close all; clc;

% ------------------------------------------------------------------------
% ATENÇÃO: ajuste os caminhos abaixo antes de rodar.
% ------------------------------------------------------------------------

basePath        = 'C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Artigo_graos e cascas\Resultado após curadoria';
msdialFile      = 'Area_0_20267301240.txt';
injOrderFile    = 'Ordem_de_injeçao_GxC.xlsx';
injOrderSheet   = 'Planilha1';

pretratPath     = 'C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Funçoes\Tutorial-PLS-DA-Quimiometria-master';
pcaGuiPath      = 'C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Funçoes\pca_toolbox\pca_toolbox_1.5';
classGuiPath    = 'C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Funçoes\classification_toolbox_6.0\classification_toolbox_6.0';
bootstrapPath   = 'C:\Users\nadya\OneDrive\Área de Trabalho\Quimiometria\Funçoes\PLSDA boots\cluster-toolbox-v2.0-master\cluster-toolbox-v2.0-master\cluster_toolbox';

% ------------------------------------------------------------------------
% tabela exportada pelo MS-DIAL.
% Ajustar se a estrutura do arquivo mudar.
% ------------------------------------------------------------------------

featureRows = 6:593;
sampleCols  = 29:110;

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

rowsToRemove_curated = [8 13 14 15 21 22 23 26 29 30 32 36 37 38 45 47 50 52 53 54 57 59 60 61 63 64 68 70 76 80 82 86 87 88 90 91 92 93 95 97 102 103 104 105 109 110 113 114 116 120 128 129 130 133 134 135 137 138 140 143 144 145 148 150 153 155 156 161 170 176 177 179 180 183 184 185 187 190 191 192 195 205 211 212 215 218 219 220 221 222 224 225 228 229 230 231 232 233 235 236 237 238 239 240 241 243 244 248 249 251 252 254 256 258 260 262 264 265 267 268 269 271 272 274 275 276 280 281 282 285 286 287 288 290];

colsToRemove = [5 9 37 51 61];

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

[blankMask, qcMask, classC_mask, classG_mask] = localCreateMasks(SamplesName, fileType);

localCheckAlignment(X, SamplesName, qcMask, classC_mask, classG_mask, blankMask, ...
    'Apos leitura inicial');

fprintf('\nResumo inicial das amostras:\n');
fprintf('Classe C: %d\n', sum(classC_mask));
fprintf('Classe G: %d\n', sum(classG_mask));
fprintf('QC:       %d\n', sum(qcMask));
fprintf('Blank:    %d\n', sum(blankMask));

%% ========================================================================
% 3. FILTRAGEM INICIAL DE FEATURES
% ========================================================================

classC  = X(:, classC_mask);
classG  = X(:, classG_mask);
X_QC    = X(:, qcMask);
X_blank = X(:, blankMask);

% Proteção para ausencia de brancos
if isempty(X_blank)
    error('Nenhum branco foi identificado. Verifique fileType ou nomes das amostras.');
end

blankMean = nanmean(X_blank, 2);

presenceThreshold = blankFactor * blankMean;
presenceThreshold(presenceThreshold == 0 | isnan(presenceThreshold)) = defaultThreshold;

presenceC = sum(classC > repmat(presenceThreshold, 1, size(classC,2)), 2) ./ size(classC,2);
presenceG = sum(classG > repmat(presenceThreshold, 1, size(classG,2)), 2) ./ size(classG,2);

keep_presence = (presenceC >= presenceCutoffBio) | (presenceG >= presenceCutoffBio);

sampleMean = nanmean([classC classG], 2);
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
[blankMask, qcMask, classC_mask, classG_mask] = localCreateMasks(SamplesName, fileType);

localCheckAlignment(X_filtered, SamplesName, qcMask, classC_mask, classG_mask, blankMask, ...
    'Apos remocao de amostras');

fprintf('\nResumo apos remocao de amostras:\n');
fprintf('Matriz:   %d features x %d amostras\n', size(X_filtered,1), size(X_filtered,2));
fprintf('Classe C: %d\n', sum(classC_mask));
fprintf('Classe G: %d\n', sum(classG_mask));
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

% ------------------------------------------------------------------------
% Massa de amostra usada na extração (mg) - normalização sem TPA
% Se a planilha de ordem analitica tiver uma coluna "Massa" com a massa
% efetivamente pesada de cada amostra, ela é usada. Caso contrário (ou para
% QCs e células vazias), usa-se a massa nominal de 15 mg.
% ------------------------------------------------------------------------
nominalMass = 15;

if ismember('Massa', injTable.Properties.VariableNames)
    sampleMassAll = localVectorToDouble(injTable.Massa);
    fprintf('\nColuna "Massa" encontrada: usando as massas pesadas.\n');
else
    sampleMassAll = nominalMass * ones(height(injTable), 1);
    fprintf('\nColuna "Massa" nao encontrada: usando %g mg para todas as amostras.\n', nominalMass);
end

sampleMass = sampleMassAll(loc);
sampleMass = double(sampleMass(:)');
sampleMass(isnan(sampleMass) | sampleMass <= 0) = nominalMass;

fprintf('\nOrdem analitica pareada com sucesso.\n');

%% ========================================================================
% 7. MATRIZ PARA LOWESS: BIOLOGICAS + QCs
% ========================================================================

bioQCmask = classC_mask | classG_mask | qcMask;
bioQCmask = bioQCmask(:)';

X_lowess_input     = X_filtered(:, bioQCmask);
SamplesName_lowess = SamplesName(bioQCmask);
injOrder_lowess    = injOrder(bioQCmask);
batchID_lowess     = batchID(bioQCmask);
qcMask_lowess      = qcMask(bioQCmask);
sampleMass_lowess  = sampleMass(bioQCmask);

% Remover amostras sem ordem ou batch
validMask = ~isnan(batchID_lowess) & ~isnan(injOrder_lowess);

X_lowess_input     = X_lowess_input(:, validMask);
SamplesName_lowess = SamplesName_lowess(validMask);
injOrder_lowess    = injOrder_lowess(validMask);
batchID_lowess     = batchID_lowess(validMask);
qcMask_lowess      = qcMask_lowess(validMask);
sampleMass_lowess  = sampleMass_lowess(validMask);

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
sampleMass_lowess  = sampleMass_lowess(ord);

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

X_interbatch = X_lowess; 


%% ========================================================================
% 10. NORMALIZAÇÃO PELA MASSA DE AMOSTRA (SEM TPA)
% ========================================================================
% Areas corrigidas por LOWESS divididas pela massa de amostra (area/mg).
% Se todas as massas forem 15 mg, isto apenas multiplica tudo por uma
% constante e não altera RSD, testes estatisticos nem PCA/PLS-DA.

X_noTPA = bsxfun(@rdivide, X_interbatch, sampleMass_lowess);

fprintf('\nNormalização pela massa de amostra concluída (sem TPA).\n');
fprintf('Massa mínima usada: %.3f mg\n', min(sampleMass_lowess));
fprintf('Massa máxima usada: %.3f mg\n', max(sampleMass_lowess));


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

qcMeanNoTPA = nanmean(X_noTPA(:, qcMask_lowess), 2);
qcStdNoTPA  = nanstd(X_noTPA(:, qcMask_lowess), 0, 2);
qcRsdNoTPA  = 100 * qcStdNoTPA ./ qcMeanNoTPA;

fprintf('\nQC RSD mediano antes do LOWESS: %.2f %%\n', nanmedian(qcRsdBefore));
fprintf('QC RSD mediano apos LOWESS:  %.2f %%\n', nanmedian(qcRsdAfter));
fprintf('QC RSD mediano sem TPA (area/mg): %.2f %%\n', nanmedian(qcRsdNoTPA));
fprintf('QC RSD medio sem TPA (area/mg):   %.2f %%\n', nanmean(qcRsdNoTPA));

%% ========================================================================
% 12. FEATURES COM QC RSD > 30% E MATRIZ CURADA (SEM TPA)
% ========================================================================

rsdLimit = 30;

% Evitar valores infinitos
qcRsdNoTPA(isinf(qcRsdNoTPA)) = NaN;

% Features ruins: QC RSD acima do limite
badFeatureMask = qcRsdNoTPA > rsdLimit;
badFeatureIdx  = find(badFeatureMask);
badFeatureIdx_col = badFeatureIdx(:);

% Features boas: QC RSD menor ou igual ao limite ou NaN
% Se quiser remover também NaN, troque por:
% goodFeatureMask = qcRsdNoTPA <= rsdLimit;
goodFeatureMask = ~badFeatureMask;

fprintf('\nFeatures com QC RSD > %.1f %% sem TPA: %d\n', ...
    rsdLimit, numel(badFeatureIdx));

badQC_RSD_Table = table( ...
    badFeatureIdx_col, ...
    features_filtered(badFeatureIdx_col), ...
    mass_filtered(badFeatureIdx_col), ...
    rt_filtered(badFeatureIdx_col), ...
    qcRsdBefore(badFeatureIdx_col), ...
    qcRsdAfter(badFeatureIdx_col), ...
    qcRsdNoTPA(badFeatureIdx_col), ...
    'VariableNames', {'FeatureIndex_CurrentMatrix', 'FeatureName', 'Mass', 'RT', ...
    'RSD_Before_LOWESS', 'RSD_After_LOWESS', 'RSD_NoTPA'});

disp(badQC_RSD_Table)

nFeaturesCurrent = size(X_noTPA,1);
nFeaturesRemoved = numel(badFeatureIdx);
nFeaturesRemaining = sum(goodFeatureMask);

fprintf('\n=====================================================\n');
fprintf('Features atuais: %d\n', nFeaturesCurrent);
fprintf('Features removidas (QC RSD > %.1f%%): %d\n', rsdLimit, nFeaturesRemoved);
fprintf('Features restantes na matriz curada: %d\n', nFeaturesRemaining);
fprintf('=====================================================\n');

%% Gerar novas matrizes sem as features com QC RSD > 30%

X_noTPA_curated        = X_noTPA(goodFeatureMask, :);
X_interbatch_curated   = X_interbatch(goodFeatureMask, :);
X_lowess_curated       = X_lowess(goodFeatureMask, :);
X_lowess_input_curated = X_lowess_input(goodFeatureMask, :);

features_curated = features_filtered(goodFeatureMask);
mass_curated     = mass_filtered(goodFeatureMask);
rt_curated       = rt_filtered(goodFeatureMask);

qcRsdBefore_curated = qcRsdBefore(goodFeatureMask);
qcRsdAfter_curated  = qcRsdAfter(goodFeatureMask);
qcRsdNoTPA_curated  = qcRsdNoTPA(goodFeatureMask);

fprintf('\nNova matriz X_noTPA_curated criada: %d features x %d amostras\n', ...
    size(X_noTPA_curated,1), size(X_noTPA_curated,2));

% Lista das features retidas (para comparar com a lista da versão com TPA)
retainedFeaturesTable = table(features_curated(:), mass_curated(:), rt_curated(:), ...
    qcRsdNoTPA_curated(:), 'VariableNames', {'FeatureName', 'Mass', 'RT', 'QC_RSD_NoTPA'});
disp(retainedFeaturesTable)

%% ========================================================================
% 13. PCA: BIOLÓGICAS + QCs APÓS CURADORIA POR QC RSD
% ========================================================================

X_pca_all = double(X_noTPA_curated');

sample_names_pca_all = cellstr(SamplesName_lowess(:));
feature_names_pca_all = features_curated(:);

nSamplesAll = numel(sample_names_pca_all);
group_pca_all = nan(nSamplesAll, 1);

for i = 1:nSamplesAll

    name = sample_names_pca_all{i};

    if qcMask_lowess(i)
        group_pca_all(i) = 3; % QC
    elseif strncmpi(name, 'C', 1)
        group_pca_all(i) = 1; % Classe C
    elseif strncmpi(name, 'G', 1)
        group_pca_all(i) = 2; % Classe G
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
% LOWESS + inter-batch + normalização por massa (sem TPA) + curadoria por QC RSD.
%
% Importante:
% Para PCA exploratória de batch, NÃO usar Xcal_auto nem Xtest_auto.
% Aqui o autoscaling é calculado novamente usando a matriz completa
% específica desta PCA.

%% ------------------------------------------------------------------------
% 14.1 PCA DE BATCH COM BIOLÓGICAS + QCs
% ------------------------------------------------------------------------
X_batch_all = double(X_noTPA_curated');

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

% Garantir que só amostras C e G entrem
bioMask_batch = bioMask_batch & ...
    (strncmpi(SamplesName_lowess, 'C', 1) | strncmpi(SamplesName_lowess, 'G', 1));

X_batch_bio = double(X_noTPA_curated(:, bioMask_batch)');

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
% Remover QCs e manter apenas classes C e G
bioMask_only = ~qcMask_lowess(:)' & ...
    (strncmpi(SamplesName_lowess, 'C', 1) | strncmpi(SamplesName_lowess, 'G', 1));

% Matriz somente com amostras biológicas
X_pca_bio = double(X_noTPA_curated(:, bioMask_only)');

sample_names_pca_bio = cellstr(SamplesName_lowess(bioMask_only)');
feature_names_pca_bio = features_curated(:);

% Vetor de classes biológicas
y_pca_bio = nan(numel(sample_names_pca_bio), 1);

for i = 1:numel(sample_names_pca_bio)

    name = sample_names_pca_bio{i};

    if strncmpi(name, 'C', 1)
        y_pca_bio(i) = 1;
    elseif strncmpi(name, 'G', 1)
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
fprintf('Classe C: %d\n', sum(y_pca_bio == 1));
fprintf('Classe G: %d\n', sum(y_pca_bio == 2));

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
% y_pca_bio          = classes biológicas: 1 = C; 2 = G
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
fprintf('Classe C: %d amostras\n', size(Xclass1,1));
fprintf('Classe G: %d amostras\n', size(Xclass2,1));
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