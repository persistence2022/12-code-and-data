function Figure_8(folder)
if nargin==0, folder=fileparts(mfilename('fullpath'));end
A=readtable(fullfile(folder,'P3_cycles.csv'),'TextType','string','VariableNamingRule','preserve');
B=readtable(fullfile(folder,'study','pooled_comparison.csv'),'TextType','string');
w=["shift_0","shift_32","shift_64","shift_96","shift_128","shift_160","shift_192","shift_224","periodic"];
lab=["0","45","90","135","180","225","270","315","B"];
r=zeros(9,4);
for i=1:9
    v=A.matched_ratio(A.("case")==w(i));
    assert(numel(v)==22)
    r(i,:)=[nnz(v>1.1) nnz(v<.9) min(v) max(v)];
end
f=figure('Visible','off','Color','white','Units','centimeters','Position',[2 2 17.2 12.45],'Renderer','painters');
set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman','DefaultAxesFontSize',8.5,...
    'DefaultAxesLineWidth',.7,'DefaultLineLineWidth',1.2,'DefaultTextFontSize',9);
blue=[0 114 178]/255; red=[213 94 0]/255; green=[0 158 115]/255;
dark=[34 34 34]/255;
for j=1:4
    ax=axes(f,'Units','normalized','Position',[.098+.50*mod(j-1,2),.632-.49*floor((j-1)/2),.382,.289]);
    hold(ax,'on');box(ax,'on');ax.Layer='top';ax.TickDir='out';ax.TickLength=[.014 .014];
    ax.XColor=dark;ax.YColor=dark;ax.LabelFontSizeMultiplier=9/8.5;
    text(ax,-.216,1.165,['(' char(96+j) ')'],'Units','normalized','FontSize',10.5,'FontWeight','bold','Color',dark)
    if j==1
        h=bar(ax,1:9,r(:,1:2),1,'grouped','EdgeColor','none');
        h(1).FaceColor=red; h(2).FaceColor=blue;
        ylim(ax,[0 16]);yticks(ax,0:4:16)
        ylabel(ax,'Comparisons (of 22)');leg={'Above 1.10','Below 0.90'};
    else
        nx=[9 3 3];mx=nx(j-1)+.5;
        patch(ax,[.5 mx mx .5],[.9 .9 1.1 1.1],[.87 .94 .90],'EdgeColor','none','HandleVisibility','off')
        plot(ax,[.5 mx],[1 1],':','Color',[.3 .3 .3],'LineWidth',.8,'HandleVisibility','off')
        if j==2
            for k=1:8,plot(ax,[k k],r(k,3:4),'-','Color',[.4 .4 .4],'LineWidth',.85,'HandleVisibility','off');end
            h(1)=plot(ax,[1:8 8.88],r(:,4),'^','Color',red,'MarkerFaceColor',red,'MarkerSize',4.4);
            h(2)=plot(ax,[1:8 9.12],r(:,3),'v','Color',blue,'MarkerFaceColor',blue,'MarkerSize',4.4);
            ylim(ax,[.5 1.5]);yticks(ax,.6:.2:1.4)
            ylabel(ax,'Span-matched peak ratio');leg={'Maximum','Minimum'};
        else
            if j==3
                pa=["P3_40" "P3_40" "P3_40"];mo=["global_quadratic" "pooled_quadratic" "pooled_hinge"];
                xl={'Global Q','Pooled Q','Pooled H'}; ylim(ax,[.65 3]);yticks(ax,[1 1.5 2 2.5 3]);
            else
                pa=["P3_40" "P1_40" "P1_80"];mo=repmat("pooled_hinge",1,3);
                xl={'P3 / 40','P1 / 40','P1 / 80'};ylim(ax,[.89 1.20]);yticks(ax,.90:.05:1.20);
            end
            v=zeros(3,2);
            for ii=1:3
                sel=(B.path==pa(ii))&(B.model==mo(ii))&(B.window=="finite")&(B.m==5);
                v(ii,:)=[B.peak_ratio(sel&B.functional=="mean_force"),B.peak_ratio(sel&B.functional=="fixed_point_stress")];
            end
            h(1)=plot(ax,(1:3)-.095,v(:,1),'o','MarkerSize',4.7,'MarkerFaceColor',blue,'Color',blue);
            h(2)=plot(ax,(1:3)+.095,v(:,2),'s','MarkerSize',4.7,'MarkerFaceColor',red,'Color',red);
            xlim(ax,[.5 3.5]);xticks(ax,1:3);xticklabels(ax,xl)
            ylabel(ax,'Predicted / reference peak');leg={'Mean force','Shank stress'};
            if j==3,xlabel(ax,'Regression basis');else,xlabel(ax,'Path / transverse layers');end
        end
    end
    if j<3,xlim(ax,[.5 9.5]);xticks(ax,1:9);xticklabels(ax,lab);xlabel(ax,'Start phase (deg) or block');end
    ax.XTickLabelRotation=0;
    L=legend(ax,h,leg,'Box','off','Orientation','horizontal','FontName','Times New Roman','FontSize',8,'AutoUpdate','off');
    L.ItemTokenSize=[12 8];L.Units='normalized';L.Position(1:2)=[.275+.50*mod(j-1,2)-L.Position(3)/2,.947-.49*floor((j-1)/2)];
    clear h
end
set(f,'PaperUnits','centimeters','PaperPosition',[0 0 17.2 12.45],'PaperSize',[17.2 12.45]);
s=fullfile(folder,'Figure_8');
savefig(f,[s '.fig']);exportgraphics(f,[s '.pdf'],'ContentType','vector','BackgroundColor','white');print(f,[s '.svg'],'-dsvg','-vector');
if ispc,print(f,[s '.emf'],'-dmeta','-vector');end
print(f,[s '.png'],'-dpng','-r400');close(f);
end