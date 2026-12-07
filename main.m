clear
clc

%% Liste des codes a simuler.
codes = {
    %'cc_2_3',      poly2trellis(2, [2 3]),         -2,  9;
    'cc_5_7',      poly2trellis(3, [5 7]),         -2,  7;
    'cc_13_15',    poly2trellis(4, [13 15]),       -2,  7;
    %'cc_133_171',  poly2trellis(7, [133 171]),     -2,  5;
    % Partie 2.5 : codes recursifs
    'cc_1_5s7',    poly2trellis(3, [7 5], 7),      -2,  7;
    'cc_1_13s15',  poly2trellis(4, [15 13], 15),   -2,  6;
};

choix = 1:size(codes, 1);   % Indices des codes a simuler.

%% Parametres de simulation
% -------------------------------------------------------------------------
K = 1024;                   % Nombre de bits de message par trame
M = 2;                      % Modulation BPSK <=> 2 symboles

EbN0dB_step = 0.5;          % Pas de EbN0 (dB)

nbrErreur = 100;            % Nombre d'erreurs a observer par point
nbrBitMax = 2e7;            % Plafond de bits simules par point
TEBMin    = 3e-6;           % Les points sous ce TEB sont consideres non fiables

nbrTramesDebit = 300;       % Nombre de trames pour la mesure du debit (serie)

%% Calcul parallèle.
% -------------------------------------------------------------------------
if isempty(gcp('nocreate'))
    parpool('local', 8);    % J'ai 8 coeurs sur ma machine.
end

%% Boucle sur les codes.
% -------------------------------------------------------------------------
for iCode = choix
    nom      = codes{iCode, 1};
    treillis = codes{iCode, 2};

    nMemory = log2(treillis.numStates);             % Memoire m du code
    n       = log2(treillis.numOutputSymbols);      % Bits codes par section
    N       = (K + nMemory) * n;                    % Bits codes par trame (treillis ferme)
    R       = K / N;                                % Rendement (fermeture incluse)

    EbN0dB = codes{iCode, 3} : EbN0dB_step : codes{iCode, 4};   % Points a simuler
    EbN0   = 10.^(EbN0dB/10);
    EsN0   = R * log2(M) * EbN0;
    sigmaz2 = 1 ./ (2 * EsN0);                      % Variance du bruit

    sigmaz2_sim = fliplr(sigmaz2);
    nPts = numel(EbN0dB);

    TEB_sim = zeros(1, nPts);
    TEP_sim = zeros(1, nPts);

    fprintf('\n=== %s : %d etats, R = %.3f, %d points ===\n', nom, treillis.numStates, R, nPts);
    t_code = tic;

    parfor iSNR = 1:nPts
        pqtNbr = 0;     % Nombre de trames envoyees
        bitErr = 0;     % Nombre de bits faux
        pqtErr = 0;     % Nombre de trames fausses
        sig    = sqrt(sigmaz2_sim(iSNR));

        while (bitErr < nbrErreur && pqtNbr * K < nbrBitMax)
            pqtNbr = pqtNbr + 1;

            u = randi([0, 1], K, 1);            % Message aleatoire
            c = cc_encode_fast(u, treillis);    % Encodage (treillis ferme)
            x = 1 - 2 * c;                      % Modulation BPSK
            y = x + sig * randn(size(x));       % Canal AWGN
            Lc = 2 * y / sigmaz2_sim(iSNR);     % Demodulation : LLR
            u_dec = cc_decode_fast(Lc, treillis);   % Viterbi souple

            BE = sum(u(:) ~= reshape(u_dec(1:K), [], 1));   % Erreurs de la trame
            bitErr = bitErr + BE;
            pqtErr = pqtErr + double(BE > 0);
        end

        TEB_sim(iSNR) = bitErr / (pqtNbr * K);
        TEP_sim(iSNR) = pqtErr / pqtNbr;
    end

    % Retour a l'ordre croissant de EbN0
    TEB = fliplr(TEB_sim);
    TEP = fliplr(TEP_sim);

    % Les points sous TEBMin ou sans erreur ne sont pas fiables : on les met a 0
    % (ils sont ignores au trace).
    TEP(TEB < TEBMin) = 0;
    TEB(TEB < TEBMin) = 0;

    fprintf('Simulation terminee en %.1f s\n', toc(t_code));

    %% Mesure du debit (en serie, dernier point de EbN0)
    sig = sqrt(sigmaz2(end));
    T_tx = 0; T_rx = 0;
    for p = 1:nbrTramesDebit
        t0 = tic;
        u = randi([0, 1], K, 1);
        c = cc_encode_fast(u, treillis);
        x = 1 - 2 * c;
        T_tx = T_tx + toc(t0);

        y = x + sig * randn(size(x));
        Lc = 2 * y / sigmaz2(end);

        t0 = tic;
        cc_decode_fast(Lc, treillis);
        T_rx = T_rx + toc(t0);
    end
    debitTX = nbrTramesDebit * K / 8 / T_tx / 1e6;     % Mo/s
    debitRX = nbrTramesDebit * K / 8 / T_rx / 1e3;     % ko/s (comme le script d'origine)
    fprintf('Debit Tx : %.2f Mo/s | Debit Rx : %.2f ko/s\n', debitTX, debitRX);

    %% Grandeurs pour le tableau de synthese
    dspec = distspec(treillis);
    dfree = dspec.dfree;

    %% Reference non codee
    Pb_u = qfunc(sqrt(2 * EbN0));       % Probabilite d'erreur binaire non codee
    Pe_u = 1 - (1 - Pb_u).^K;           % Probabilite d'erreur par trame

    %% Sauvegarde : un fichier par code
    save([nom '.mat'], 'EbN0dB', 'TEB', 'TEP', 'R', 'K', 'N', 'Pb_u', 'Pe_u', ...
        'debitTX', 'debitRX', 'dfree', 'nMemory');

    %% Affichage console
    fprintf('|  Eb/N0 dB  |    TEB    |    TEP    |\n');
    for i = 1:nPts
        fprintf('|   %7.2f  |  %.2e |  %.2e |\n', EbN0dB(i), TEB(i), TEP(i));
    end
end

%% Trace de tous les codes sur un meme graphique
% -------------------------------------------------------------------------
grandeur = 'TEP';           % Grandeur a afficher : 'TEB' ou 'TEP'

figure(1); clf; hold on
EbN0_ref = -2:0.1:12;
Pb_ref = qfunc(sqrt(2 * 10.^(EbN0_ref/10)));    % BPSK non code : probabilite d'erreur binaire
if strcmp(grandeur, 'TEP')
    semilogy(EbN0_ref, 1 - (1 - Pb_ref).^K, 'k--', ...      % Probabilite d'erreur par trame non codee
        'LineWidth', 1.5, 'DisplayName', 'BPSK non code');
else
    semilogy(EbN0_ref, Pb_ref, 'k--', ...
        'LineWidth', 1.5, 'DisplayName', 'BPSK non code');
end

fprintf('\n=== Synthese ===\n');
fprintf('|    Code     | R ouvert | m | Etats | dfree | EbN0 @1e-5 | Gain (dB) | Debit Rx (ko/s) |\n');
EbN0_nc = 10 * log10(qfuncinv(1e-5)^2 / 2);     % EbN0 non code pour Pb = 1e-5

for iCode = choix
    nom = codes{iCode, 1};
    r = load([nom '.mat']);
    ok = r.TEB > 0;                              % points fiables seulement
    courbe = r.(grandeur);                       % TEB ou TEP selon l'option
    semilogy(r.EbN0dB(ok), courbe(ok), 'o-', 'LineWidth', 1.5, ...
        'DisplayName', strrep(nom, '_', ' '));

    % EbN0 pour TEB = 1e-5 par interpolation (si le point est atteint)
    EbN0_1e5 = NaN;
    if any(ok) && min(r.TEB(ok)) < 1e-5
        x = r.EbN0dB(ok); y = log10(r.TEB(ok));
        [y, idx] = sort(y); x = x(idx);
        [y, ia] = unique(y); x = x(ia);
        EbN0_1e5 = interp1(y, x, -5);
    end
    fprintf('| %-11s |   1/2    | %d |  %3d  |  %3d  |   %6.2f   |  %6.2f   |   %10.2f    |\n', ...
        nom, r.nMemory, 2^r.nMemory, r.dfree, EbN0_1e5, EbN0_nc - EbN0_1e5, r.debitRX);
end

set(gca, 'YScale', 'log');
ylim([1e-6 1]); xlim([-2 12]); grid on
xlabel('$\frac{E_b}{N_0}$ en dB', 'Interpreter', 'latex', 'FontSize', 14)
ylabel(grandeur, 'Interpreter', 'latex', 'FontSize', 14)
legend('Location', 'southwest')
