clc; clear; close all;

Ts = 1;  tMax = 50;  t = 0:Ts:tMax;

%% Initialization
n = 5;  N = numel(t);
x = zeros(n,N);     x(:,1)    = [0.9 0.5 0.01 0 0]';
xHat = x;           xHat(:,1) = [0.2 0.2 0.2    0.2 0.2]';
u = zeros(2,N);
Rd = zeros(1,N);  Cd = Rd;

%% Observer parameters
ALPHA = 0.8;   % < 1
BETA  = 1.2;   % > 1
kap1  = 0.01;     % L1 = kap1*L
kap2  = 0.005;     % L2 = kap2*L
nSub  = 1;   % observer sub-steps per Ts

C = [1 0 0 0 0
         0 1 0 0 0
         0 0 0 1 0
         0 0 0 0 1];
p = size(C,1);

VARIANCE = 0.01*diag([0.0015; 0.0015; 0.001; 0.005]);
v = sqrt(VARIANCE)*randn(4,N);

%% LMI design:  P*A_k + A_k'*P - 2*C'*Q*C + 2*lambda*P <= 0  for all grid Jacobians

lambda = 0.1;  qMax = 50;  epsP = 1e-3;

P = sdpvar(n,n,'symmetric');
Q = diag(sdpvar(p,1));

Constraints = [P >= epsP*eye(n), Q >= 0, Q <= qMax*eye(p)];
Tg = [0.01 0.5 1];  Ng = [0 0.5 1];  Ig = [0 0.5 1];  Rg = [0 1];  Cg = [0 1];
for a = Tg, for b = Ng, for c = Ig, for d = Rg, for e5 = Cg
    A = TumorJacobian([a b c d e5]');
    Constraints = [Constraints, ...
        P*A + A'*P - 2*C'*Q*C + 2*lambda*P <= 0]; %#ok<AGROW>
end, end, end, end, end

ops = sdpsettings('solver','','verbose',0);   % or 'mosek', 'sedumi'
sol = optimize(Constraints,[],ops);
if sol.problem ~= 0
    error('LMI infeasible or solver failed: %s', sol.info);
end

Pv = value(P);  Qv = value(Q);
L  = Pv \ (C'*Qv);                 % n x p, satisfies P*L = C'*Q
L1 = kap1*L;
L2 = kap2*L;

% Checks at several operating points (all must be < 0)
for a = Tg
    A = TumorJacobian([a 0.5 0.5 0.5 0.5]');
    fprintf('T=%.2f: max real eig(A-LC) = %g\n', a, max(real(eig(A-L*C))));
end
fprintf('min eig(P) = %g (must be > 0)\n', min(eig(Pv)));
disp('L ='); disp(L)

%% Reaching Law Parameters

K1T = 0.001;  K2T = 0.01;  K1N = 0.5;  K2N = 0.5;

%% Outer Controller Gains

rhoT = 0.9;  phiT = 1.3;  rhoN = 0.9;  phiN = 1.3;

%% Inner Control Parameters

rhoRC = 0.9;  phiRC = 1.3;

%% Reference Signals

Td = zeros(size(t));  Nd = ones(size(t));

%% Adaptive Gains
beta1 = 0.01;  beta2 = 0.01;
LHAT = zeros(2,N);  LHAT(:,1) = [0.01 0.01]';

%% Saturation
uMax = 1;

%% Main Loop
for i = 2:N
    % Plant
    x(:,i) = TummorImmuneDynamics(x(:,i-1),u(:,i-1),Ts);
    y = C*x(:,i-1) + v(:,i-1);              % noisy measurement

    % Observer (uses only y and u; true state is NOT passed)
    xHat(:,i) = ObserverWithOutputErrors(xHat(:,i-1),u(:,i-1),Ts,nSub, ...
                                         L1,L2,ALPHA,BETA,y,C);

    % FxT Control
    [Rd(i),Cd(i),Rdotd,Cdotd] = CalculateRdotdCdotd(xHat(:,i),Rd(i-1),Cd(i-1),Ts, ...
                                    K1T,K2T,K1N,K2N,Td(i),Nd(i),rhoT,phiT,rhoN,phiN);

    [u(:,i),LHAT(:,i)] = AdaptiveFXTControl(xHat(:,i),Ts,Rd(i),Cd(i),Rdotd,Cdotd, ...
                                    rhoRC,phiRC,LHAT(:,i-1),beta1,beta2);

    % Saturation
    u(1,i) = max(0,min(uMax,u(1,i)));
    u(2,i) = max(0,min(uMax,u(2,i)));
end

%% ================= Enhanced Plots =================
close all;

% ---- Global typographic / axis style ----
set(groot,'defaultAxesFontName','Times New Roman', ...
          'defaultTextFontName','Times New Roman', ...
          'defaultAxesFontSize',12, ...
          'defaultAxesTickDir','out', ...
          'defaultAxesBox','off', ...
          'defaultFigureColor','w');

stateVars  = {'T','N','I','R','C'};

% Curated palette (ColorBrewer-inspired)
trueColors = [0.85 0.20 0.20;   % T - vermilion
              0.10 0.45 0.85;   % N - royal blue
              0.20 0.70 0.35;   % I - green
              0.95 0.55 0.10;   % R - orange
              0.55 0.25 0.75];  % C - violet
estColor   = [0.10 0.10 0.10];  % near-black dashed estimate
refColor   = [0.35 0.35 0.35];

refs = {Td, Nd, [], Rd, []};   % references where they exist

%% ---------- Figure 1: True vs. Estimated states ----------
fig1 = figure('Name','Observer Performance','Color','w', ...
              'Units','normalized');
tl = tiledlayout(3,2,'TileSpacing','compact','Padding','compact');

for k = 1:5
    ax = nexttile; hold(ax,'on'); grid(ax,'on');
    ax.GridAlpha = 0.18; ax.GridLineStyle = '--';
    ax.Box = 'off'; ax.Color = [0.985 0.985 0.985];
    ax.XMinorTick = 'on'; ax.YMinorTick = 'on'; ax.MinorGridAlpha = 0.10;

    % Translucent band between true and estimate -> instantly visualizes error
    fill(ax,[t, fliplr(t)], [x(k,:), fliplr(xHat(k,:))], ...
         trueColors(k,:), 'FaceAlpha',0.13,'EdgeColor','none', ...
         'HandleVisibility','off');

    plot(ax,t, x(k,:),    '-',  'Color', trueColors(k,:), ...
         'LineWidth',2.0,'DisplayName',[' $' stateVars{k} '$']);
    plot(ax,t, xHat(k,:), '--', 'Color', estColor, ...
         'LineWidth',1.6,'DisplayName',['\ $\hat{' stateVars{k} '}$']);

    if ~isempty(refs{k})
        plot(ax,t, refs{k}, ':', 'Color', refColor, ...
             'LineWidth',1.9,'DisplayName','Reference');
    end

    % RMSE badge (bottom-right so it never fights the legend)
    rmse = sqrt(mean((x(k,:)-xHat(k,:)).^2));
    text(ax,0.98,0.05, sprintf('RMSE = %.3e',rmse), ...
         'Units','normalized','HorizontalAlignment','right', ...
         'VerticalAlignment','bottom','FontSize',10, ...
         'BackgroundColor',[1 1 1 0.82], ...
         'EdgeColor',[0.6 0.6 0.6],'Margin',3);

    ylabel(ax,['$' stateVars{k} '$'],'Interpreter','latex','FontSize',12);
    if k == 5
        xlabel(ax,'Time $t$','Interpreter','latex','FontSize',11);
    end
    legend(ax,'Location','best','Interpreter','latex', ...
           'FontSize',10,'Box','off');
end

% Extra tile: ||e||_2 in the empty slot
ax = nexttile; hold(ax,'on'); grid(ax,'on');
ax.GridAlpha = 0.18; ax.GridLineStyle = '--'; ax.Box = 'off';
ax.Color = [0.985 0.985 0.985];
errN = sqrt(sum((x - xHat).^2,1));
area(ax,t, errN,'FaceColor',[0.85 0.20 0.20], ...
     'FaceAlpha',0.25,'EdgeColor','none');
plot(ax,t, errN,'-','Color',[0.70 0.10 0.10],'LineWidth',1.9);
xlabel(ax,'Time $t$','Interpreter','latex','FontSize',11);
ylabel(ax,'$\|e(t)\|_2$','Interpreter','latex','FontSize',12);
title(ax,'Estimation-error norm','Interpreter','latex', ...
      'FontSize',13,'FontWeight','bold');

%% ---------- Figure 2: Control inputs ----------
fig2 = figure('Name','Control Inputs','Color','w', ...
              'Units','normalized','Position',[0.62 0.55 0.35 0.33]);
ax = axes(fig2); hold(ax,'on'); grid(ax,'on');
ax.GridAlpha = 0.18; ax.GridLineStyle = '--'; ax.Box = 'off';
ax.Color = [0.985 0.985 0.985];

area(ax,t, uMax*ones(size(t)),'FaceColor',[0.92 0.92 0.92], ...
     'EdgeColor','none','FaceAlpha',0.6,'HandleVisibility','off');

h1 = plot(ax,t,u(1,:),'-','Color',[0.85 0.20 0.20],'LineWidth',2.1);
h2 = plot(ax,t,u(2,:),'-','Color',[0.10 0.45 0.85],'LineWidth',2.1);
h3 = plot(ax,t,uMax*ones(size(t)),'k--','LineWidth',1.3);

legend(ax,[h1 h2 h3],{'$\alpha$','$q$','Saturation limit'}, ...
       'Interpreter','latex','FontSize',11,'Location','best','Box','off');
xlabel(ax,'Time $t$','Interpreter','latex','FontSize',13);
ylabel(ax,'Magnitude','Interpreter','latex','FontSize',13);
title(ax,'Control Inputs','Interpreter','latex','FontSize',14,'FontWeight','bold');
ylim(ax,[-0.05 1.10*uMax]);

%% ---------- Figure 3: Per-state estimation error ----------
fig3 = figure('Name','Estimation Error','Color','w', ...
              'Units','normalized','Position',[0.62 0.05 0.35 0.42]);
ax = axes(fig3); hold(ax,'on'); grid(ax,'on');
ax.GridAlpha = 0.18; ax.GridLineStyle = '--'; ax.Box = 'off';
ax.Color = [0.985 0.985 0.985];

E = x - xHat;
for k = 1:5
    plot(ax,t,E(k,:),'-','Color',trueColors(k,:),'LineWidth',1.8, ...
         'DisplayName',['$e_' stateVars{k} '$']);
end
yline(ax,0,'k-','LineWidth',0.9,'HandleVisibility','off');
xlabel(ax,'Time $t$','Interpreter','latex','FontSize',13);
ylabel(ax,'Estimation error','Interpreter','latex','FontSize',13);
title(ax,'Estimation Error Components','Interpreter','latex', ...
      'FontSize',14,'FontWeight','bold');
legend(ax,'Location','best','Interpreter','latex','FontSize',10, ...
       'NumColumns',2,'Box','off');

%% ===================== Local functions =====================
function A = TumorJacobian(x)
    r1=1.5; r2=1; r3=0.01; a12=1; a13=0.5; a21=1; a31=1;
    N_T=0.5; N_N=0.1; N_I=0.2; eps_=0.0008; d3=0.2;
    k1=1; k2=1; k3=0.3; gam=0.082; sig=0.9;
    T=x(1); Nn=x(2); I=x(3); R=x(4); Cc=x(5);
    g = 1-exp(-Cc);  dg = exp(-Cc);
    A = zeros(5);
    A(1,:) = [ r1*(1-2*T/k1) - a12*Nn - a13*I - N_T*g - R, -a12*T, -a13*T, -T, -N_T*dg*T ];
    A(2,:) = [ -a21*Nn, r2*(1-2*Nn/k2) - a21*T - N_N*g - eps_*R, 0, -eps_*Nn, -N_N*dg*Nn ];
    A(3,:) = [ r3*I*k3/(T+k3)^2 - a31*I, 0, r3*T/(T+k3) - a31*T - d3 - N_I*g, 0, -N_I*dg*I ];
    A(4,4) = -gam;
    A(5,5) = -sig;
end

function xHat = ObserverWithOutputErrors(xHat,u,Ts,nSub,L1,L2,ALPHA,BETA,y,C)
    h = Ts/nSub;
    for m = 1:nSub
        K1 = F(xHat);
        K2 = F(xHat + h*K1/4);
        K3 = F(xHat + h*K1/8 + h*K2/8);
        K4 = F(xHat - h*K2/2 + h*K3);
        K5 = F(xHat + 3*h*K1/16 + 9*h*K4/16);
        K6 = F(xHat - 3*h*K1/7 + 2*h*K2/7 + 12*h*K3/7 - 12*h*K4/7 + 8*h*K5/7);
        xHat = xHat + (h/90)*(7*K1 + 32*K3 + 12*K4 + 32*K5 + 7*K6);
    end

    function dx = F(z)
        r1=1.5; r2=1; r3=0.01; a12=1; a13=0.5; a21=1; a31=1;
        N_T=0.5; N_N=0.1; N_I=0.2; epsilon=0.0008; d3=0.2;
        k1=1; k2=1; k3=0.3; gamma=0.082; sigma=0.9;
        ey = y - C*z;                          % recomputed at every stage
        dx = [ z(1)*(1-z(1)/k1)*r1 - a12*z(2)*z(1) - a13*z(1)*z(3) ...
                 - N_T*(1-exp(-z(5)))*z(1) - z(4)*z(1);
               z(2)*(1-z(2)/k2)*r2 - a21*z(2)*z(1) ...
                 - N_N*(1-exp(-z(5)))*z(2) - epsilon*z(4)*z(2);
               r3*z(1)*z(3)/(z(1)+k3) - a31*z(1)*z(3) - d3*z(3) ...
                 - N_I*(1-exp(-z(5)))*z(3);
               -gamma*z(4) + u(1);
               -sigma*z(5) + u(2) ] ...
             + L1*(abs(ey).^ALPHA.*sign(ey)) + L2*(abs(ey).^BETA.*sign(ey));
    end
end