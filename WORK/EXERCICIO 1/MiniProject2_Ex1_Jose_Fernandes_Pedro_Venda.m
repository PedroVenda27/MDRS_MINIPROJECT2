%% Task 1 - Most available path
clear; clc;
                                        % Remember to run this in the
                                        % correct folder. Otherwise it will
                                        % not find InputDataProject2.mat
load('../InputDataProject2.mat')        % Nodes, Links, L, T1, T2
nNodes= size(Nodes,1);
nLinks= size(Links,1);
nT1= size(T1,1);                     % Flows Service 1
nT2= size(T2,1);                     % Flows Service 2
T= [T1; T2];                         
nFlows= nT1 + nT2;
lenLinks= L(sub2ind(size(L),Links(:,1),Links(:,2)));   % Length of each link (Km)

% Availability of each link
MTTR= 12;
CC= 220;
MTBF= (CC*365*24)./L;
A= MTBF./(MTBF + MTTR);
A(isnan(A))= 1;
costA= -log(A);                       

%% Paths of the solution
% sP{1,f}{1} - Normal Path (Service 1); Service Path (Service 2) 
% sP{2,f}{1} - Backup Path (Service 2) 
sP= cell(2,nFlows);

% Service 1 - Most available path / Shortest path
for f= 1:nT1
    [path,~]= kShortestPath(costA,T(f,1),T(f,2),1);
    sP{1,f}= path;
    sP{2,f}= [];
end

% Service 2: pair of disjoint / Highest availability 
for f= nT1+1:nFlows
    [firstPaths,secondPaths,~]= kShortestPathPairs(costA,T(f,1),T(f,2),inf);
    bestAv= -1;
    for i= 1:length(firstPaths)
        a1= prod(A(sub2ind(size(A),firstPaths{i}(1:end-1),firstPaths{i}(2:end))));
        a2= prod(A(sub2ind(size(A),secondPaths{i}(1:end-1),secondPaths{i}(2:end))));
        av= 1 - (1-a1)*(1-a2);
        if av > bestAv
            bestAv= av;
            best= i;
        end
    end
    sP{1,f}= firstPaths(best);       
    sP{2,f}= secondPaths(best);
    fprintf("Path pair of flow %d computed\n", f-nT1);
end

sol= ones(1,nFlows);                
R= calcSolution(nNodes,Links,L,A,T,sP,sol,nT1);

%% 1.a
% Average availability of each service
fprintf("\n1.a\n");
for f= 1:nFlows
    if f <= nT1
        fprintf("S1 flow %2d (%2d->%2d): avail. = %.7f  Path: %s\n", f, T(f,1), T(f,2), R.avail(f), num2str(sP{1,f}{1}));
    else
        fprintf("S2 flow %2d (%2d->%2d): avail. = %.7f  Service: %s | Backup: %s\n", f-nT1, T(f,1), T(f,2), ...
            R.avail(f), num2str(sP{1,f}{1}), num2str(sP{2,f}{1}));
    end
end
fprintf("Avg. availability Service 1 = %.7f\n", R.availS1);
fprintf("Avg. availability Service 2 = %.7f\n", R.availS2);

%% 1.b
% Required capacity in each direction of each link (calcLinkBand1to1)
fprintf("\n1.b\n");
for i= 1:nLinks
    fprintf("{%2d-%2d}: %6.1f %6.1f Gbps", Links(i,1), Links(i,2), R.Cap(i,3), R.Cap(i,4));
    if R.reqCap(i) > 200
        fprintf("  -> more than 200 Gbps!");
    elseif R.reqCap(i) > 100
        fprintf("  -> upgrade to 200 Gbps (cost %.1f)", 500 + 0.5*lenLinks(i));
    end
    fprintf("\n");
end
fprintf("Upgraded links (%d):", numel(R.upgraded));
fprintf(" {%d-%d}", Links(R.upgraded,:)');
fprintf("\nInvestment cost = %.1f\n", R.invest);

%% 1.c
% Link loads without failures
fprintf("\n1.c\n");
for i= 1:nLinks
    fprintf("{%2d-%2d}: %6.1f %6.1f Gbps\n", Links(i,1), Links(i,2), R.Loads(i,3), R.Loads(i,4));
end
fprintf("Worst link load = %.2f Gbps\n", R.worstLoad);
fprintf("Avg. link load  = %.2f Gbps\n", R.avgLoad);

%% 1.d
% Calculate Energy Consumption and identify Sleeping Mode Links 
fprintf("\n1.d\n");
fprintf("Energy consumption = %.1f\n", R.energy);
fprintf("Links in sleeping mode (%d):", numel(R.sleeping));
fprintf(" {%d-%d}", Links(R.sleeping,:)');
fprintf("\n");

% save for Task 4
save('Task1_resultados.mat','R','sP','sol');

%% plots
figure;
bar(1:nLinks, R.Cap(:,3:4));
hold on
plot([0 nLinks+1], [100 100], 'r--', 'LineWidth', 1.2);
plot([0 nLinks+1], [200 200], 'k--', 'LineWidth', 1.2);
hold off
grid on
xticks(1:nLinks)
xticklabels(compose('%d-%d', Links(:,1), Links(:,2)))
xtickangle(90)
ylabel('Required capacity (Gbps)')
legend('Direction 1', 'Direction 2', '100 Gbps', '200 Gbps', 'Location', 'northwest');
title('1.b - Required capacity per link');

figure;
bar(1:nLinks, R.Loads(:,3:4));
grid on
xticks(1:nLinks)
xticklabels(compose('%d-%d', Links(:,1), Links(:,2)))
xtickangle(90)
ylabel('Link load (Gbps)')
legend('Direction 1', 'Direction 2', 'Location', 'northwest');
title('1.c - Link loads without failures');



%% EvalNetwork - Calculates upgrades, investment, loads, and energy

% INPUT: ( nNodes ; Links ; lenLinks ; T ; sP ; sol )      
% OUTPUT:  energy ; invest ; feasible ; Cap ; Loads )   

function [energy,invest,feasible,Cap,Loads] = evalNetwork(nNodes,Links,lenLinks,T,sP,sol) 

    % required capacity with 1:1 protection (worst single link failure)
    Cap= calcLinkBand1to1(nNodes,Links,T,sP,sol);
    reqCap= max(Cap(:,3:4),[],2);              % highest of the 2 directions
    feasible= all(reqCap <= 200);
    upgraded= reqCap > 100;                    % links upgraded to 200 Gbps

    % investment cost: 500 + 0.5*length for each upgraded link
    invest= sum(500 + 0.5*lenLinks(upgraded));

    % loads without failures: Service 1 paths and Service 2 service paths
    Loads= calcLinkLoads(nNodes,Links,T,sP(1,:),sol);
    active= any(Loads(:,3:4) > 0, 2);          % links in operation (the others are in sleeping mode)

    % energy: 14+0.1*len (100 Gbps) or 20+0.2*len (200 Gbps) in operation; 4 in sleeping mode
    eOn= (14 + 0.1*lenLinks).*(~upgraded) + (20 + 0.2*lenLinks).*upgraded;
    energy= sum(eOn(active)) + 4*sum(~active);
end

%% CalcSolution - Combines everything and calculates the availability of each service.

% INPUT: nNodes; Links; L ; A ; T ; sP ; sol ; nT1              
% OUTPUT: R - structure with availabilities, capacities, investment, loads and energy

function R = calcSolution(nNodes,Links,L,A,T,sP,sol,nT1)

    nFlows= size(T,1);
    lenLinks= L(sub2ind(size(L),Links(:,1),Links(:,2)));

    [R.energy,R.invest,R.feasible,R.Cap,R.Loads]= evalNetwork(nNodes,Links,lenLinks,T,sP,sol);
    R.reqCap= max(R.Cap(:,3:4),[],2);
    R.upgraded= find(R.reqCap > 100);
    R.sleeping= find(~any(R.Loads(:,3:4) > 0, 2));
    R.worstLoad= max(max(R.Loads(:,3:4)));
    R.avgLoad= mean(mean(R.Loads(:,3:4)));

    % availability of each flow
    % Service 1: product of the availabilities of the links of the path
    % Service 2: pair of disjoint paths -> 1 - (1-a1)*(1-a2)
    R.avail= zeros(1,nFlows);
    for f= 1:nFlows
        a1= pathAvail(A,sP{1,f}{sol(f)});
        if f <= nT1
            R.avail(f)= a1;
        else
            a2= pathAvail(A,sP{2,f}{sol(f)});
            R.avail(f)= 1 - (1-a1)*(1-a2);
        end
    end
    R.availS1= mean(R.avail(1:nT1));
    R.availS2= mean(R.avail(nT1+1:end));
end

%% - pathAvail	Availability of a path (product of the links)
function a= pathAvail(A,path)
    a= prod(A(sub2ind(size(A),path(1:end-1),path(2:end))));
end