function Figure_9(folder,study)
if nargin<1, folder=fileparts(mfilename('fullpath'));end
if nargin<2, study=fullfile(folder,'study');end
P=readtable(fullfile(study,'phase_designs.csv'),'TextType','string','VariableNamingRule','preserve');
A=readtable(fullfile(study,'affine_limits.csv'),'TextType','string','VariableNamingRule','preserve');
A=A(A.("case")=="inner"&A.bolt==4,:);
assert(height(A)==1)
X=(0:15)'*5.625;
windows=["finite","repeating"];
radii=["inner","outer"];
ratio=zeros(16,2,2);
for w=1:2
    for k=1:2
        T=sortrows(P(P.("case")==radii(k)&P.window==windows(w)&P.m==5,:),'start_deg');
        assert(isequal(T.start_deg,X))
        ratio(:,k,w)=T.peak_ratio;
        if w==1 && k==1
            assert(all(T.reference_bolt==A.bolt))
            lower=T.two_pair_bound_N;
        end
    end
end
[peak,idx]=max(lower);
assert(abs(peak-A.pair_bound_N)<1e-5 && peak<=A.minimax_N)
W=17.2; H=6.7;
f=figure('Visible','off','Color','white','Units','centimeters','Position',[2 2 W H],...
    'Renderer','painters','InvertHardcopy','off','PaperUnits','centimeters',...
    'PaperPosition',[0 0 W H],'PaperSize',[W H]);
set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman',...
    'DefaultAxesFontSize',8.5,'DefaultAxesLineWidth',.7,'DefaultLineLineWidth',1.0,'DefaultTextFontSize',8.5);
blue=[0 114 178]/255; red=[213 94 0]/255; dark=[34 34 34]/255;
xlo=-3.5; xhi=90;
for j=1:3
    pos=[.086+.329*(j-1),.193,.235,.65];
    ax=axes(f,'Units','normalized','Position',pos);
    hold(ax,'on');box(ax,'on');ax.Layer='top';ax.TickDir='out';ax.TickLength=[.017 .017];
    ax.XColor=dark;ax.YColor=dark;ax.LabelFontSizeMultiplier=9/8.5;
    xlim(ax,[xlo xhi]);xticks(ax,0:22.5:90);ax.XTickLabelRotation=0;
    text(ax,-.33,1.134,['(' char(96+j) ')'],'Units','normalized','FontSize',10.5,'FontWeight','bold','Color',dark)
    if j==1
        ylim(ax,[-65 1610]);yticks(ax,0:300:1500);
        plot(ax,[xlo xhi],A.minimax_N*[1 1],'--','Color',[.4 .4 .4],'LineWidth',.85,'HandleVisibility','off');
        text(ax,44,1498,sprintf('Minimax %.0f N',A.minimax_N),'HorizontalAlignment','center','Color',dark)
        h=plot(ax,X,lower,'-o','Color',blue,'MarkerFaceColor','w','MarkerSize',4.1,'LineWidth',.95);
        text(ax,X(1)+7,52,sprintf('%.1f N',lower(1)),'Color',blue)
        text(ax,X(idx),peak-178,sprintf('%.0f N',peak),'HorizontalAlignment','center','Color',blue)
        ylabel(ax,'Force error (N)');xlabel(ax,'First test phase (deg)');
        labels={'Two-pair lower bound'};
    else
        ylim(ax,[.11 1.415]);yticks(ax,.2:.2:1.4)
        patch(ax,[xlo xhi xhi xlo],[.9 .9 1.1 1.1],[.87 .94 .90],'EdgeColor','none','HandleVisibility','off')
        plot(ax,[xlo xhi],[1 1],':','Color',[.3 .3 .3],'LineWidth',.8,'HandleVisibility','off')
        outer=plot(ax,X,ratio(:,2,j-1),'--o','Color',red,'MarkerFaceColor',red,'MarkerEdgeColor','none','MarkerSize',2.55,'LineWidth',.85);
        inner=plot(ax,X,ratio(:,1,j-1),'-o','Color',blue,'MarkerFaceColor','w','MarkerSize',4.65,'LineWidth',.80);
        plot(ax,X,ratio(:,2,j-1),'o','MarkerFaceColor',red,'MarkerEdgeColor','none','MarkerSize',2.55,'HandleVisibility','off');
        h=[inner outer];
        ylabel(ax,'Predicted / reference peak');xlabel(ax,'First calibration phase (deg)');
        labels={'Inner','Outer'};
    end
    L=legend(ax,h,labels,'Box','off','Orientation','horizontal','FontName','Times New Roman','FontSize',8,'AutoUpdate','off');
    L.ItemTokenSize=[14 8];L.Units='normalized';
    L.Position(1:2)=[pos(1)+pos(3)/2-L.Position(3)/2,.93-L.Position(4)/2];
    clear h
end
drawnow
s=fullfile(folder,'Figure_9');
savefig(f,[s '.fig'])
exportgraphics(f,[s '.pdf'],'ContentType','vector','BackgroundColor','white')
print(f,[s '.svg'],'-dsvg','-vector')
if ispc,print(f,[s '.emf'],'-dmeta','-vector');end
print(f,[s '.png'],'-dpng','-r800')
close(f)
end
