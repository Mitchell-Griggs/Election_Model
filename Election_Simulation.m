% Adjustable parameters that you can use to test this model:
d1 = 0.1*3; d2 = 0.1*1;  % These are the delays tau_1 and tau_2.
X0 = [0.5;0];  % These are the initial values (X_1(0),X_2(0))^\intercal.
strat = @(t,x2) x2*1;
opp = @(t,x1d2) (1-heaviside(x1d2-0.5));
fin = @(t,x1d1) (1-heaviside(x1d1-0.5))+0.1;
sigma1 = 0.2*0;
sigma2 = 0.9*0;



simulation = 0;
% No-noise simulation:  Comment this and the very last "end" out for the noisy/single-test cases:
%for simulation = 1:10

if simulation == 1
    strat = @(t,x2)0; opp = @(t,x1d2)0; fin = @(t,x1d1)0; d1=0; d2=0;
elseif simulation == 2
    strat = @(t,x2)1/2; opp = @(t,x1d2)0; fin = @(t,x1d1)0; d1=0; d2=0;
elseif simulation == 3
    strat = @(t,x2)1; opp = @(t,x1d2)0; fin = @(t,x1d1)0; d1=0; d2=0;
elseif simulation == 4
    strat = @(t,x2)0; opp = @(t,x1d2)1; fin = @(t,x1d1)0; d1=0; d2=0;
elseif simulation == 5
    strat = @(t,x2)x2; opp = @(t,x1d2)1; fin = @(t,x1d1)1; d1=0; d2=0;
elseif simulation == 6
    strat = @(t,x2)x2; opp = @(t,x1d2) (1-heaviside(x1d2-0.5)); fin = @(t,x1d1) (1-heaviside(x1d1-0.5))+0.1; d1 = 0; d2 = 0;
elseif simulation == 7
    strat = @(t,x2)x2; opp = @(t,x1d2) (1-heaviside(x1d2-0.5)); fin = @(t,x1d1) (1-heaviside(x1d1-0.5))+0.1; d1 = 0.1; d2 = 0.1;
elseif simulation == 8
    strat = @(t,x2)x2; opp = @(t,x1d2) (1-heaviside(x1d2-0.5)); fin = @(t,x1d1) (1-heaviside(x1d1-0.5))+0.1; d1 = 0.2; d2 = 0.1;
elseif simulation == 9
    strat = @(t,x2)x2; opp = @(t,x1d2) (1-heaviside(x1d2-0.5)); fin = @(t,x1d1) (1-heaviside(x1d1-0.5))+0.1; d1 = 0.3; d2 = 0.1;
elseif simulation == 10
    strat = @(t,x2)x2; opp = @(t,x1d2) (1-heaviside(x1d2-0.5)); fin = @(t,x1d1) (1-heaviside(x1d1-0.5))+0.1; d1 = 0.4; d2 = 0.1;
end


% The rest of this script runs the simulation using an augmented time mesh (derived in Chapter 6 of my thesis).
hR = 2^-5; % Initial step size.
T = 1;

% Create the augmented mesh (used to allow for various delay values):
mesh0 = hR:hR:T;
NrValuesPotentially = 1:100; % The upper bound Nr on this needs to have Nr*dr >= T, for r = 1,2.
N1 = find(NrValuesPotentially*d1>=T,1);
N2 = find(NrValuesPotentially*d2>=T,1);
TO = [mesh0,(1:N1)*d1,(1:N2)*d2];
TO = sort(TO);    TO = TO(0<TO&TO<=T);    TO = unique(TO);
TC = TO;
for i = 0:N1
    for j = 0:N2
        TC = [TC,TC - i*d1 - j*d2];
        TC = sort(TC);    TC = TC(0<TC&TC<=T);    TC = unique(round(TC,10));
    end
end
TC = sort(TC);    TC = TC(0<TC&TC<=T);    TC = unique(TC);
t = TC; % Time.
%t = round(t,10);
N = length(t);

rng('default')

% Generate BMs:
dW1mesh0initial = sqrt(hR)*randn;
W1mesh0 = zeros(1,length(mesh0));
W1mesh0(1,1) = dW1mesh0initial;
W1mesh0(1,2:end) = dW1mesh0initial + cumsum(sqrt(hR)*randn(1,length(mesh0)-1));
dW1mesh0 = zeros(1,length(mesh0)-1);
for n = 1:length(mesh0)-1
    dW1mesh0(n) = W1mesh0(n+1)-W1mesh0(n);
end
% % Test these:
% figure(7); plot(mesh0(1:end),cumsum([dW1mesh0initial,dW1mesh0]),':r',[0,mesh0],[0,W1mesh0],'--b'); legend('sum of $dW_1(t)$','$W_1(t)$','Interpreter','latex')
W1 = zeros(1,N);
for n = 1:N
    if (t(n)==mesh0)==zeros(1,length(mesh0))
        if n == 1
            indexnext = find(round(t,5)==round(mesh0(1,1),5),1);
            mu = 0 + (t(1)-0)/(t(indexnext)-0)*(W1mesh0(1,1)-0);
            sigma = sqrt((t(indexnext) - t(1)) * (t(1) - 0) / (t(indexnext) - 0));
            W1(1,n) = normrnd(mu,sigma);
        elseif n < find(round(t,5)==round(mesh0(1),5),1)
            mu = W1(1,n-1) + (t(n)-t(n-1))/(t(indexnext)-t(n-1))*(W1mesh0(1,1)-W1(1,n-1));
            sigma = sqrt((t(indexnext) - t(n)) * (t(n) - t(n-1)) / (t(indexnext) - t(n)));
            W1(1,n) = normrnd(mu,sigma);
        elseif n == find(round(t,5)==round(mesh0(1),5),1) 
            W1(1,n) = W1mesh0(1,1);
        elseif n > find(round(t,5)==round(mesh0(1),5),1) 
        if isempty(find(round(mesh0,5)==round(t(n),5),1))
            meshindexnext = find(mesh0>t(n),1);
            indexnext = find(round(t,5)==round(mesh0(1,meshindexnext),5),1);
            mu = W1(1,n-1) + (t(n)-t(n-1))/(t(indexnext)-t(n-1))*(W1mesh0(1,meshindexnext)-W1(1,n-1));
            sigma = sqrt((t(indexnext) - t(n)) * (t(n) - t(n-1)) / (t(indexnext) - t(n)));
            W1(1,n) = normrnd(mu,sigma);
        else
            W1(1,n) = W1mesh0(1,meshindexnext);
        end
        end
    else
        index = find(round(mesh0,5)==round(t(n),5),1);
        W1(1,n) = W1mesh0(1,index);
    end
end
dW1 = zeros(1,length(t));
for n = 1:N-1
    dW1(1,n) = W1(1,n+1) - W1(1,n);
end

% W2:
dW2mesh0initial = sqrt(hR)*randn;
W2mesh0 = zeros(1,length(mesh0));
W2mesh0(1,1) = dW2mesh0initial;
W2mesh0(1,2:end) = dW2mesh0initial + cumsum(sqrt(hR)*randn(1,length(mesh0)-1));
dW2mesh0 = zeros(1,length(mesh0)-1);
for n = 1:length(mesh0)-1
    dW2mesh0(n) = W2mesh0(n+1)-W2mesh0(n);
end
% % Test these:
% figure(8); plot(mesh0(1:end),cumsum([dW2mesh0initial,dW2mesh0]),':r',[0,mesh0],[0,W2mesh0],'--b'); legend('sum of $dW_2(t)$','$W_2(t)$','Interpreter','latex')
W2 = zeros(1,N);
for n = 1:N
    if (t(n)==mesh0)==zeros(1,length(mesh0))
        if n == 1
            indexnext = find(round(t,5)==round(mesh0(1,1),5),1);
            mu = 0 + (t(1)-0)/(t(indexnext)-0)*(W2mesh0(1,1)-0);
            sigma = sqrt((t(indexnext) - t(1)) * (t(1) - 0) / (t(indexnext) - 0));
            W2(1,n) = normrnd(mu,sigma);
        elseif n < find(round(t,5)==round(mesh0(1),5),1)
            mu = W2(1,n-1) + (t(n)-t(n-1))/(t(indexnext)-t(n-1))*(W2mesh0(1,1)-W2(1,n-1));
            sigma = sqrt((t(indexnext) - t(n)) * (t(n) - t(n-1)) / (t(indexnext) - t(n)));
            W2(1,n) = normrnd(mu,sigma);
        elseif n == find(round(t,5)==round(mesh0(1),5),1) 
            W2(1,n) = W2mesh0(1,1);
        elseif n > find(round(t,5)==round(mesh0(1),5),1) 
        if isempty(find(round(mesh0,5)==round(t(n),5),1))
            meshindexnext = find(mesh0>t(n),1);
            indexnext = find(round(t,5)==round(mesh0(1,meshindexnext),5),1);
            mu = W2(1,n-1) + (t(n)-t(n-1))/(t(indexnext)-t(n-1))*(W2mesh0(1,meshindexnext)-W2(1,n-1));
            sigma = sqrt((t(indexnext) - t(n)) * (t(n) - t(n-1)) / (t(indexnext) - t(n)));
            W2(1,n) = normrnd(mu,sigma);
        else
            W2(1,n) = W2mesh0(1,meshindexnext);
        end
        end
    else
        index = find(round(mesh0,5)==round(t(n),5),1);
        W2(1,n) = W2mesh0(1,index);
    end
end
dW2 = zeros(1,length(t));
for n = 1:N-1
    dW2(1,n) = W2(1,n+1) - W2(1,n);
end






X = zeros(2,length(t));
for n = 0:N-1
    if n == 0
        tn = 0;
        h = t(1);
        Xn = X0;
        Xd1 = X0;
        Xd2 = X0;
        f = [strat(tn,Xn(2))*(1-Xn(1)) + opp(tn,Xd2(1))*Xn(1)*(Xn(1)-1) ; fin(tn,Xd1(1))];
        g1 = [sigma1*(1-Xn(1)) ; 0];
        g2 = [sigma2*Xn(1)*(1-Xn(1)) ; 0];
        X(:,n+1) = Xn + f*h + g1*dW1(1,n+1) + g2*dW2(1,n+1);
    else
        tn = t(n);
        h = t(n+1)-t(n);
        Xn = X(:,n);
        if tn <= d1
            Xd1 = X0;
        else
            td1index = find(round(t,5)==round(tn-d1,5),1); Xd1 = X(:,td1index);
        end
        if tn <= d2
            Xd2 = X0;
        else
            td2index = find(round(t,5)==round(tn-d2,5),1); Xd2 = X(:,td2index);
        end
        f = [strat(tn,Xn(2))*(1-Xn(1)) + opp(tn,Xd2(1))*Xn(1)*(Xn(1)-1) ; fin(tn,Xd1(1))];
        g1 = [sigma1*(1-Xn(1)) ; 0];
        g2 = [sigma2*Xn(1)*(1-Xn(1)) ; 0];
        X(:,n+1) = Xn + f*h + g1*dW1(1,n+1) + g2*dW2(1,n+1);
    end
end


figure(1)
hold on
plot([0,t],[X0(1),X(1,:)],'k','LineWidth',2)
plot([0,t],[X0(2),X(2,:)],'r','LineWidth',1)
plot([-0.2,1],[0.5,0.5],'k:')
legend('Polling ($X_1(t)$)','Cumulative Expenses ($X_2(t)$)','Location','Northeast','Interpreter','latex')
set(gca,'xtick',[-1,0,T],'FontSize',16)
xticklabels({'-1','0','Election','Interpreter','latex'})
xlabel('$t$','Interpreter','latex','FontSize',16)
set(gca,'ytick',[0,0.25,0.5,0.75,1],'FontSize',16)
ylabel('Polling','Interpreter','latex','FontSize',16)
title('SDDE Model of Popularity','Interpreter','latex','FontSize',16)
axis([0,1.05,-0.05,1.25])
set(gcf,'position',[200,100,800,300])
%saveas(gcf,'Example3.eps','epsc')




if simulation == 1
    tA = [0,t]; A = [X0(1),X(1,:)];
elseif simulation == 2
    tB = [0,t]; B = [X0(1),X(1,:)];
elseif simulation == 3
    tC = [0,t]; C = [X0(1),X(1,:)];
elseif simulation == 4
    tD = [0,t]; D = [X0(1),X(1,:)];
elseif simulation == 5
    tE = [0,t]; E = [X0(1),X(1,:)];
elseif simulation == 6
    tF = [0,t]; F = [X0(1),X(1,:)];
elseif simulation == 7
    tG = [0,t]; G = [X0(1),X(1,:)];
elseif simulation == 8
    tH = [0,t]; H = [X0(1),X(1,:)];
elseif simulation == 9
    tI = [0,t]; I = [X0(1),X(1,:)];
elseif simulation == 10
    tJ = [0,t]; J = [X0(1),X(1,:)];
end


%end