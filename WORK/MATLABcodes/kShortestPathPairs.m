function [firstPaths,secondPaths,totalPairCosts] = kShortestPathPairs(costMatrix,source,destination,k_pairs)
% [firstPaths,secondPaths,pairCosts] = kShortestPathPairs(costMatrix,Source,Destination,k_pairs)
%
% - Returns the first K link disjoint path pairs (up to k_pairs) from node Source to node
%   Destination in a network of N nodes represented by the NxN matrix costMatrix.
% - If maximum K is less than k_paths, it returns all K path pairs
% - In costMatrix, cost of 'inf' represents the 'absence' of a link 
% - The cost of a path pair is the sum of the costs of the paths. 
% - On each path pair, the cost of the first path is always less or equal
%   than the cost of the second path. 
%
% Outputs:
% [firstPaths] : the list of K first paths of each pair (in cell array 1 x K)
% [secondPaths]: the list of K second paths of each pair (in cell array 1 x K)
% [pairCosts]  : costs of the K pairs of paths (in array 1 x K)
    firstPaths= {};
    secondPaths= {};
    totalPairCosts= 0;
    sP1aux= {};
    sP2aux= {};
    ponteiro= 0;
    tCost= 0;
    [shortestPath,totalCost] = kShortestPath(costMatrix,source,destination,inf);
    auxP= shortestPath;
    costP= totalCost;
    for i= 1:length(costP)
        costMatrixAux= costMatrix;
        path1= auxP{i};
        for j=2:length(path1)
            costMatrixAux(path1(j),path1(j-1))= inf;
            costMatrixAux(path1(j-1),path1(j))= inf;
        end
        [shortestPath,totalCost] = kShortestPath(costMatrixAux,source,destination,k_pairs);
        for j= 1:length(totalCost)
            ponteiro= ponteiro+1;
            path2= shortestPath{j};
            sP1aux{ponteiro}= path1;
            sP2aux{ponteiro}= path2;
            tCost(ponteiro)= costP(i) + totalCost(j);
        end
    end
    [tCost,ordem]= sort(tCost);
    sP1aux= sP1aux(ordem);
    sP2aux= sP2aux(ordem);
    limite= length(sP1aux);
    pos= 1;
    ponteiro= 2;
    firstPaths{pos}= sP1aux{pos};
    secondPaths{pos}= sP2aux{pos};
    totalPairCosts(pos)= tCost(pos);
    while ponteiro<limite && pos < k_pairs
        copiar= true;
        for i= 1:pos
            if isequal(sP1aux{ponteiro},secondPaths{i}) && isequal(sP2aux{ponteiro},firstPaths{i})
                copiar= false;
                break;
            end
        end
        if copiar
            pos= pos+1;
            firstPaths{pos}= sP1aux{ponteiro};
            secondPaths{pos}= sP2aux{ponteiro};
            totalPairCosts(pos)= tCost(ponteiro);
        end
        ponteiro= ponteiro+1;
    end
end

function [shortestPaths, totalCosts] = kShortestPath(netCostMatrix, source, destination, k_paths)
    if source > size(netCostMatrix,1) || destination > size(netCostMatrix,1)
        warning('The source or destination node are not part of netCostMatrix');
        shortestPaths=[];
        totalCosts=[];
    else
        %---------------------INITIALIZATION---------------------
        k=1;
        [path cost] = dijkstra(netCostMatrix, source, destination);
        %P is a cell array that holds all the paths found so far:
        if isempty(path)
            shortestPaths=[];
            totalCosts=[];
        else
            path_number = 1; 
            P{path_number,1} = path; P{path_number,2} = cost; 
            current_P = path_number;
            %X is a cell array of a subset of P (used by Yen's algorithm below):
            size_X=1;  
            X{size_X} = {path_number; path; cost};
            %S path_number x 1
            S(path_number) = path(1); %deviation vertex is the first node initially
            %***********************
            % K = 1 is the shortest path returned by dijkstra():
            shortestPaths{k} = path ;
            totalCosts(k) = cost;
            %***********************
            %--------------------------------------------------------
            while (k < k_paths   &&   size_X ~= 0 )
                %remove P from X
                for i=1:length(X)
                    if  X{i}{1} == current_P
                        size_X = size_X - 1;
                        X(i) = [];%delete cell
                        break;
                    end
                end
                %---------------------------------------
                P_ = P{current_P,1}; %P_ is current P, just to make is easier for the notations
                %Find w in (P_,w) in set S, w was the dev vertex used to found P_
                w = S(current_P);
                for i = 1: length(P_)
                    if w == P_(i)
                        w_index_in_path = i;
                    end
                end
                for index_dev_vertex= w_index_in_path: length(P_) - 1   %index_dev_vertex is index in P_ of deviation vertex
                    temp_netCostMatrix = netCostMatrix;
                    %------
                    %Remove vertices in P before index_dev_vertex and there incident edges
                    for i = 1: index_dev_vertex-1
                        v = P_(i);
                        temp_netCostMatrix(v,:)=inf;
                        temp_netCostMatrix(:,v)=inf;
                    end
                    %------
                    %remove incident edge of v if v is in shortestPaths (K) U P_  with similar sub_path to P_....
                    SP_sameSubPath=[];
                    index =1;
                    SP_sameSubPath{index}=P_;
                    for i = 1: length(shortestPaths)
                        if length(shortestPaths{i}) >= index_dev_vertex
                            if P_(1:index_dev_vertex) == shortestPaths{i}(1:index_dev_vertex)
                                index = index+1;
                                SP_sameSubPath{index}=shortestPaths{i};
                            end
                        end            
                    end       
                    v_ = P_(index_dev_vertex);
                    for j = 1: length(SP_sameSubPath)
                        next = SP_sameSubPath{j}(index_dev_vertex+1);
                        temp_netCostMatrix(v_,next)=inf;   
                    end
                    %------
                    %get the cost of the sub path before deviation vertex v
                    sub_P = P_(1:index_dev_vertex);
                    cost_sub_P=0;
                    for i = 1: length(sub_P)-1
                        cost_sub_P = cost_sub_P + netCostMatrix(sub_P(i),sub_P(i+1));
                    end
                    %call dijkstra between deviation vertex to destination node    
                    [dev_p c] = dijkstra(temp_netCostMatrix, P_(index_dev_vertex), destination);
                    if ~isempty(dev_p)
                        path_number = path_number + 1;
                        P{path_number,1} = [sub_P(1:end-1) dev_p] ;  %concatenate sub path- to -vertex -to- destination
                        P{path_number,2} =  cost_sub_P + c ;
                        S(path_number) = P_(index_dev_vertex);
                        size_X = size_X + 1; 
                        X{size_X} = {path_number;  P{path_number,1} ;P{path_number,2} };
                    else
                        %warning('k=%d, isempty(p)==true!\n',k);
                    end      
                end
                %---------------------------------------
                %Step necessary otherwise if k is bigger than number of possible paths
                %the last results will get repeated !
                if size_X > 0
                    shortestXCost= X{1}{3};  %cost of path
                    shortestX= X{1}{1};        %ref number of path
                    for i = 2 : size_X
                        if  X{i}{3} < shortestXCost
                            shortestX= X{i}{1};
                            shortestXCost= X{i}{3};
                        end
                    end
                    current_P = shortestX;
                    %******
                    k = k+1;
                    shortestPaths{k} = P{current_P,1};
                    totalCosts(k) = P{current_P,2};
                    %******
                else
                    %k = k+1;
                end
            end
        end
    end
end

function [shortestPath, totalCost] = dijkstra(netCostMatrix, s, d)
    n = size(netCostMatrix,1);
    for i = 1:n
        % initialize the farthest node to be itself;
        farthestPrevHop(i) = i; % used to compute the RTS/CTS range;
        farthestNextHop(i) = i;
    end
    % all the nodes are un-visited;
    visited(1:n) = false;
    distance(1:n) = inf;    % it stores the shortest distance between each node and the source node;
    parent(1:n) = 0;
    distance(s) = 0;
    for i = 1:(n-1)
        temp = [];
        for h = 1:n
             if ~visited(h)  % in the tree;
                 temp=[temp distance(h)];
             else
                 temp=[temp inf];
             end
        end
         [t, u] = min(temp);      % it starts from node with the shortest distance to the source;
         visited(u) = true;         % mark it as visited;
         for v = 1:n                % for each neighbors of node u;
             if ( ( netCostMatrix(u, v) + distance(u)) < distance(v) )
                 distance(v) = distance(u) + netCostMatrix(u, v);   % update the shortest distance when a shorter shortestPath is found;
                 parent(v) = u;     % update its parent;
             end
         end
    end
    shortestPath = [];
    if parent(d) ~= 0   % if there is a shortestPath!
        t = d;
        shortestPath = [d];
        while t ~= s
            p = parent(t);
            shortestPath = [p shortestPath];
            
            if netCostMatrix(t, farthestPrevHop(t)) < netCostMatrix(t, p)
                farthestPrevHop(t) = p;
            end
            if netCostMatrix(p, farthestNextHop(p)) < netCostMatrix(p, t)
                farthestNextHop(p) = t;
            end
            t = p;      
        end
    end
    totalCost = distance(d);
end