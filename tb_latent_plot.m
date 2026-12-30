function tb_latent_plot(out)
% Visual checks for the estimates in exposure_checks.csv.
if nargin==0, out=fullfile(fileparts(mfilename('fullpath')),'results'); end
B=readtable(fullfile(fileparts(mfilename('fullpath')),'ltbi2014.csv'));
A=readmatrix(fullfile(out,'exposure_checks.csv'),'NumHeaderLines',1);
b=100*B{:,3:5}./B.population; y=5:-1:1;
f=makefig(); blue=[0 .31 .64]; red=[.74 .19 .08];
axes('Position',[.151 .28 .35 .65],'Box','on','TickDir','in','XColor','k','YColor','k'); hold on
for k=1:5
    plot(b(k,2:3),[1 1]*y(k),'k-','LineWidth',1.6)
end
plot(b(:,1),y,'ko','MarkerFaceColor','k','MarkerSize',5.4)
plot(100*A(A(:,1)==1 & A(:,2)==0,9),y+.18,'s','Color',blue,'MarkerSize',6,'LineWidth',1.35)
plot(100*A(A(:,1)==4 & A(:,2)==0,9),y-.18,'^','Color',red,'MarkerSize',6,'LineWidth',1.35)
set(gca,'YTick',1:5,'YTickLabel',{'Brazil','South Africa','Philippines','Indonesia','India'},'XTick',0:20:80)
ylim([.45 5.55]); xlim([0 85]); xlabel('Latent infection in 2014 (%)')
text(.5,-.33,'(a)','Units','normalized','HorizontalAlignment','center')
axes('Position',[.60 .28 .375 .65],'Box','on','TickDir','in','XColor','k','YColor','k'); hold on
plot([.203 .203],[.45 5.55],'k:','LineWidth',1)
v=A(A(:,1)==4 & A(:,2)==0,4); u=A(A(:,1)==4 & A(:,2)==2,4);
for k=1:5
    plot([v(k) u(k)],[y(k)+.09 y(k)-.09],'-','Color',[.45 .45 .45],'LineWidth',1.1)
end
plot(v,y+.09,'^','Color',red,'MarkerSize',6,'LineWidth',1.35)
plot(u,y-.09,'d','Color',blue,'MarkerFaceColor',blue,'MarkerSize',5.5)
set(gca,'YTick',1:5,'YTickLabel',{'BRA','ZAF','PHL','IDN','IND'},'XTick',0:.1:.3)
ylim([.45 5.55]); xlim([-.01 .316]); xlabel('Fitted reinfection coefficient, q')
text(.5,-.33,'(b)','Units','normalized','HorizontalAlignment','center')
savefigs(f,out,'Temp7')
end

function f=makefig()
f=figure('Visible','off','Color','w','Units','inches','Position',[.5 .5 8.4 3.55],...
    'PaperUnits','inches','PaperPosition',[0 0 8.4 3.55],'PaperSize',[8.4 3.55],...
    'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman',...
    'DefaultAxesFontSize',13,'DefaultLineLineWidth',1.45,'DefaultAxesLineWidth',.85);
end

function savefigs(f,out,name)
print(f,fullfile(out,[name '_vector.eps']),'-depsc','-vector','-r300');
print(f,fullfile(out,[name '.pdf']),'-dpdf','-vector','-r300');
print(f,fullfile(out,[name '.png']),'-dpng','-r300');
% Fixed 300 dpi EPS from the lossless MATLAB rendering. This retains the
% system typeface even when PostScript substitutes a built-in Times font.
rgb=imread(fullfile(out,[name '.png']));
[h,w,channels]=size(rgb); assert(channels==3)
sx=w*72/300; sy=h*72/300;
fid=fopen(fullfile(out,[name '.eps']),'w');
assert(fid>0)
fprintf(fid,'%%!PS-Adobe-3.0 EPSF-3.0\n%%%%BoundingBox: 0 0 %d %d\n',ceil(sx),ceil(sy));
fprintf(fid,'%%%%HiResBoundingBox: 0 0 %.5f %.5f\n%%%%EndComments\ngsave\n',sx,sy);
fprintf(fid,'%.5f %.5f scale\n%d %d 8 [%d 0 0 -%d 0 %d]\n',sx,sy,w,h,w,h,h);
fprintf(fid,'/picstr %d string def\n{currentfile picstr readhexstring pop} false 3 colorimage\n',w*3);
bytes=permute(rgb,[3 2 1]); lines=reshape(bytes,60,[]);
fprintf(fid,[repmat('%02X',1,60) '\n'],lines);
fprintf(fid,'grestore\nshowpage\n%%%%EOF\n');
fclose(fid);
close(f)
end
