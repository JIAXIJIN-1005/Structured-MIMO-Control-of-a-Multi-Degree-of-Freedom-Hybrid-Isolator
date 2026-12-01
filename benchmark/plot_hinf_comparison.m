outdir=fullfile(fileparts(fileparts(mfilename('fullpath'))),'results');
load(fullfile(outdir,'comparison_results.mat'),'benchmark');
c=benchmark;cfg=c.parameters;candidate=c.candidate;
font='Times New Roman';
navy=[0.47 0.20 0.35];teal=[0.92 0.57 0.07];orange=[0.89 0.25 0.16];
set(groot,'defaultAxesFontName',font,'defaultTextFontName',font,...
 'defaultAxesFontSize',16,'defaultTextFontSize',16,'defaultAxesLineWidth',.8,...
 'defaultAxesTickDir','out','defaultFigureColor','w');
T=readtable(fullfile(outdir,'method_comparison.csv'));
names={'Passive','Decentralized LQR','Full MIMO LQR','H-infinity feedback','Structured FIR'};
fig=figure('Visible','off','Color','w','Position',[80 60 1240 650]);
tl=tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
y=1:5;
ax=nexttile(tl); hold(ax,'on');
patch(ax,[0 17 17 0],[4.55 4.55 5.45 5.45],[1.00 0.94 0.84],...
    'EdgeColor','none','HandleVisibility','off');
for k=1:5
    plot(ax,[0 T.FrequencyAttenuation_dB(k)],[y(k)+0.12 y(k)+0.12],'-','Color',[0.83 0.72 0.66],'LineWidth',1.0);
    plot(ax,[0 T.TimeAttenuation_dB(k)],[y(k)-0.12 y(k)-0.12],'-','Color',[0.87 0.78 0.67],'LineWidth',1.0);
    plot(ax,T.FrequencyAttenuation_dB(k),y(k)+0.12,'o','Color',navy,'MarkerFaceColor',navy,'MarkerSize',7);
    plot(ax,T.TimeAttenuation_dB(k),y(k)-0.12,'s','Color',teal,'MarkerFaceColor',teal,'MarkerSize',6);
end
h_frequency=plot(ax,nan,nan,'o','Color',navy,'MarkerFaceColor',navy,'MarkerSize',7);
h_time=plot(ax,nan,nan,'s','Color',teal,'MarkerFaceColor',teal,'MarkerSize',6);
set(ax,'YTick',y,'YTickLabel',names,'YDir','reverse'); xlim(ax,[0 17]); ylim(ax,[0.5 5.5]);
xlabel(ax,'Attenuation relative to passive (dB)'); title(ax,'Isolation performance');
leg=legend(ax,[h_frequency h_time],{'Frequency domain','Time domain'},...
    'Location','southoutside','Box','off','Orientation','horizontal');
leg.FontName=font; leg.FontSize=16;
ax=nexttile(tl); hold(ax,'on');
patch(ax,[0 66 66 0],[4.55 4.55 5.45 5.45],[1.00 0.94 0.84],...
    'EdgeColor','none','HandleVisibility','off');
barh(ax,y,T.PeakVoltage_V,0.52,'FaceColor',[0.82 0.62 0.43],'EdgeColor','none');
barh(ax,5,T.PeakVoltage_V(5),0.52,'FaceColor',navy,'EdgeColor','none');
xline(ax,60,'--','Color',orange,'LineWidth',1.2);
text(ax,58,0.73,'60 V limit','Color',orange,'HorizontalAlignment','right', ...
    'FontName',font,'FontSize',16);
set(ax,'YTick',y,'YTickLabel',[],'YDir','reverse'); xlim(ax,[0 66]); ylim(ax,[0.5 5.5]);
xticks(ax,0:10:60);ax.TickLabelInterpreter='none';
xlabel(ax,'Peak voltage (V)'); title(ax,'Actuator demand');
allax=findall(fig,'Type','axes');
for k=1:numel(allax), set(allax(k),'FontName',font,'FontSize',16,'LineWidth',0.8,'Box','off','XGrid','on','GridAlpha',0.12); allax(k).Title.FontSize=18; end
exportgraphics(fig,fullfile(outdir,'Figure_12.png'),'Resolution',450);
write_vector(fig,outdir,'Figure_12'); close(fig);

% Figure 13: transparent summary of the prescribed perturbation samples.
fig=figure('Visible','off','Color','w','Position',[80 60 980 570]);
ax=axes(fig); hold(ax,'on');
patch(ax,[1e-3 3e-2 3e-2 1e-3],[4.55 4.55 5.45 5.45],...
    [1.00 0.94 0.84],'EdgeColor','none','HandleVisibility','off');
for k=1:5
    plot(ax,[T.RobustMedianCost(k),T.RobustWorstCost(k)],[k,k],'-',...
        'Color',[0.80 0.68 0.59],'LineWidth',2.0,'HandleVisibility','off');
    plot(ax,T.RobustMedianCost(k),k,'o','Color',navy,'MarkerFaceColor',navy,'MarkerSize',7,'HandleVisibility','off');
    plot(ax,T.RobustWorstCost(k),k,'s','Color',orange,'MarkerFaceColor',orange,'MarkerSize',7,'HandleVisibility','off');
end
h1=plot(ax,nan,nan,'o','Color',navy,'MarkerFaceColor',navy,'MarkerSize',7);
h2=plot(ax,nan,nan,'s','Color',orange,'MarkerFaceColor',orange,'MarkerSize',7);
set(ax,'YTick',1:5,'YTickLabel',names,'YDir','reverse','FontName',font,'FontSize',16,...
    'XScale','log','XGrid','on','GridAlpha',0.14,'Box','off','LineWidth',0.8);
ylim(ax,[0.5 5.5]); xlabel(ax,'Normalized cost');
title(ax,'Cost over 36 prescribed parameter perturbations','FontSize',16);
leg=legend(ax,[h1 h2],{'Median','Worst sample'},'Location','southoutside',...
    'Orientation','horizontal','Box','off'); leg.FontName=font; leg.FontSize=14;
exportgraphics(fig,fullfile(outdir,'Figure_15.png'),'Resolution',450);
write_vector(fig,outdir,'Figure_15'); close(fig);

% Paired perturbation figure, recalculated for the new feedback benchmark.
gain=100*(c.robust.cost(:,4)-c.robust.cost(:,5))./c.robust.cost(:,4);
[~,worst]=max(c.robust.cost(:,4));
fig=figure('Visible','off','Position',[60 60 1000 650]);
tl=tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
coords={(1:36)',100*c.robust.uncertainty(:,1),100*c.robust.uncertainty(:,2),100*c.robust.uncertainty(:,3)};
titles={'(a) Prescribed samples','(b) Mass and inertia','(c) Task-space stiffness','(d) Effective actuation gain'};
labels={'Perturbation sample index','Mass and inertia change (%)','Stiffness change (%)','Gain change (%)'};
for j=1:4
 ax=nexttile(tl);hold(ax,'on');
 scatter(ax,coords{j},gain,32,navy,'filled');
 scatter(ax,coords{j}(worst),gain(worst),68,orange,'s','LineWidth',1.3);
 xlabel(ax,labels{j});ylabel(ax,'Cost reduction (%)');title(ax,titles{j},'FontWeight','normal');
 ylim(ax,[0 45]);grid(ax,'on');ax.GridAlpha=.12;ax.Box='off';
 if j==1,xticks(ax,[1 6 12 18 24 30 36]);xlim(ax,[.3 36.7]);end
end
leg=legend(ax,{'Paired sample','Highest H-infinity cost'},'Location','southoutside','Orientation','horizontal','Box','off');
leg.Layout.Tile='south';
exportgraphics(fig,fullfile(outdir,'Figure_S3.png'),'Resolution',450);
write_vector(fig,outdir,'Figure_S3');close(fig);

% Detailed nominal spectra and voltage-limited time responses.
fig=figure('Visible','off','Position',[60 60 1140 760]);
tl=tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
colors=[.50 .50 .50;teal;navy];styles={':','--','-'};
ax=nexttile(tl);hold(ax,'on');
dense_frequency=linspace(2,42,1000);
for j=1:3
 id=[1 4 5];f=dense_metric(candidate,c.controller_K{id(j)},c.controller_W{id(j)},dense_frequency);
 plot(ax,dense_frequency,20*log10(max(f.output_singular,realmin)),'Color',colors(j,:),'LineStyle',styles{j},'LineWidth',1.6);
end
xlabel(ax,'Frequency (Hz)');ylabel(ax,'Task-error gain (dB)');title(ax,'(a) Linear disturbance rejection','FontWeight','normal');
xlim(ax,[2 42]);
legend(ax,{'Passive','H-infinity feedback','Structured FIR'},'Location','northeast','Box','off');
ax=nexttile(tl);hold(ax,'on');
for j=2:3
 id=[1 4 5];f=dense_metric(candidate,c.controller_K{id(j)},c.controller_W{id(j)},dense_frequency);
 plot(ax,dense_frequency,20*log10(max(f.voltage_singular,realmin)),'Color',colors(j,:),'LineStyle',styles{j},'LineWidth',1.6);
end
xlabel(ax,'Frequency (Hz)');ylabel(ax,'Modal-voltage gain (dB)');title(ax,'(b) Linear control demand','FontWeight','normal');
xlim(ax,[2 42]);
ax=nexttile(tl);hold(ax,'on');
for j=2:3
 id=[1 4 5];y=squeeze(c.time.output(:,:,id(j)));
 weighted=sqrt(sum((sqrtm(cfg.error_weight)*y).^2,1));
 plot(ax,c.time.time,weighted,'Color',colors(j,:),'LineStyle',styles{j},'LineWidth',1.0);
end
xlim(ax,[6 8]);xlabel(ax,'Time (s)');ylabel(ax,'Weighted error norm');title(ax,'(c) Voltage-limited error response','FontWeight','normal');
ax=nexttile(tl);hold(ax,'on');
for j=2:3
 id=[1 4 5];u=candidate.voltage_transform*squeeze(c.time.voltage(:,:,id(j)));
 plot(ax,c.time.time,max(abs(u),[],1),'Color',colors(j,:),'LineStyle',styles{j},'LineWidth',1.0);
end
xlim(ax,[6 8]);ylim(ax,[0 65]);yline(ax,60,':','60 V','Color',orange);
xlabel(ax,'Time (s)');ylabel(ax,'Peak channel voltage (V)');title(ax,'(d) Physical actuator demand','FontWeight','normal');
for ax=findall(fig,'Type','axes')',grid(ax,'on');ax.GridAlpha=.12;ax.Box='off';ax.FontSize=16;end
exportgraphics(fig,fullfile(outdir,'Figure_S4.png'),'Resolution',450);
write_vector(fig,outdir,'Figure_S4');close(fig);

% Realize both controllers to check their common weighted peak-gain criterion.
peak=zeros(2,1);peak_frequency=zeros(2,1);clipping=zeros(2,1);
for j=1:2
 id=j+3;K=c.controller_K{id};W=c.controller_W{id};
 L=size(W,3);n=3*(L-1);H=reshape(W(:,:,2:end),3,n);
 shift=zeros(n);shift(4:end,1:end-3)=eye(n-3);Br=[eye(3);zeros(n-3,3)];
 Aa=[candidate.Ad-candidate.Bu*K candidate.Bu*H;zeros(n,6) shift];
 Ba=[candidate.Bd+candidate.Bu*W(:,:,1);Br];
 Ca=[sqrtm(cfg.error_weight)*candidate.C zeros(3,n);-sqrt(c.hinf.lambda)*K sqrt(c.hinf.lambda)*H];
 Da=[zeros(3);sqrt(c.hinf.lambda)*W(:,:,1)];
 sys=ss(Aa,Ba,Ca,Da,candidate.sample_time);
 [peak(j),wp]=getPeakGain(sys,1e-6);peak_frequency(j)=wp/(2*pi);
 u=candidate.voltage_transform*squeeze(c.time.voltage(:,:,id));
 active=round(cfg.time_warmup*cfg.sample_rate):size(u,2);
 clipping(j)=100*mean(any(abs(u(:,active))>=cfg.maximum_voltage-1e-9,1));
end
facts=jsondecode(fileread(fullfile(outdir,'facts.json')));
facts.weighted_peak=peak;facts.weighted_peak_frequency=peak_frequency;facts.clipped_sample_percent=clipping;
facts.trial_table=zeros(numel(c.trials),7);
for j=1:numel(c.trials)
 h=c.trials(j);
 facts.trial_table(j,:)=[h.lambda h.gamma 10*log10(c.frequency_metric(1).output_energy/h.metric.output_energy) h.metric.voltage_rms h.metric.spectral_radius h.metric.cost h.score];
end
[~,facts.worst_hinf_id]=max(c.robust.cost(:,4));
[~,facts.worst_fir_id]=max(c.robust.cost(:,5));
fid=fopen(fullfile(outdir,'facts.json'),'w');fprintf(fid,'%s',jsonencode(facts));fclose(fid);
fprintf('Weighted peaks Hinf %.9g FIR %.9g; clipping percentages %.6f %.6f\n',peak(1),peak(2),clipping(1),clipping(2));
fprintf('Cost improvement min/median/max %.9f %.9f %.9f\n',min(gain),median(gain),max(gain));

function write_vector(fig,out,name)
 exportgraphics(fig,fullfile(out,[name '.pdf']),'ContentType','vector');
 exportgraphics(fig,fullfile(out,[name '.svg']),'ContentType','vector');
end

function f=dense_metric(c,K,W,frequency)
 f.output_singular=zeros(size(frequency));f.voltage_singular=f.output_singular;
 for j=1:numel(frequency)
  z=exp(1i*2*pi*frequency(j)*c.sample_time);F=zeros(3);
  for k=1:size(W,3),F=F+W(:,:,k)*z^(-(k-1));end
  X=(z*eye(6)-c.Ad+c.Bu*K)\(c.Bd+c.Bu*F);
  f.output_singular(j)=max(svd(c.C*X));
  f.voltage_singular(j)=max(svd(-K*X+F));
 end
end
