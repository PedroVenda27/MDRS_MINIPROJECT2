function plotGraph(Nodes,Links,num)
% plotGraph(Nodes,Links,Num)
% 
% - Plots a graph with a set of N nodes positioned in the (x,y)-coordinates
%   defined by the Nx2 matrix Nodes and with a set of links defined in the
%   Nx2 matrix Links.
% - The plot is done in MATLAB figure number Num. 
    figure(num);
    co= Nodes(:,1)+j*Nodes(:,2);
    plot(co,'o','MarkerEdgeColor','k','MarkerFaceColor','w','MarkerSize',18)
    hold on
    for i=1:size(Links,1)
        plot([Nodes(Links(i,1),1) Nodes(Links(i,2),1)],[Nodes(Links(i,1),2) Nodes(Links(i,2),2)],'b-')
    end
    plot(co,'o','MarkerEdgeColor','k','MarkerFaceColor','w','MarkerSize',18)
    for i=1:length(co)
        text(Nodes(i,1),Nodes(i,2),sprintf('%d',i),'HorizontalAlignment','center','Color','k','FontSize',14);
    end
    grid on
    hold off
end