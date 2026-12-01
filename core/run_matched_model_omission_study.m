% Matched numerical omission study using the saved preload-sweep matrices.
% The full model is an internal reference, not experimental ground truth.
root = fileparts(fileparts(mfilename('fullpath')));
d = load(fullfile(root,'results/preload_3dof_results.mat'));
r=d.result; sc=r.preload_scan; pa=r.parameters;
[~,i0]=min(abs(sc.common_preload-460));
assert(abs(sc.common_preload(i0)-460)<1e-10);
J0=sc.J0(:,:,i0); M0=sc.M(:,:,i0); C0=sc.C(:,:,i0); K0=sc.K(:,:,i0); B0=sc.Bu(:,:,i0);
Kg0=K0-pa.background.stiffness-J0.'*diag(sc.k_eq(i0,:))*J0;
f=linspace(2,42,801); Dy=diag(pa.control.output_scale); Du=diag(pa.control.voltage_scale);
names={'Frozen reference';'Stiffness-only update';'No initial-stress stiffness'};
values=zeros(numel(sc.common_preload)*3,5); labels=cell(size(values,1),1); rr=0;
for ip=1:numel(sc.common_preload)
 M=sc.M(:,:,ip); C=sc.C(:,:,ip); K=sc.K(:,:,ip); B=sc.Bu(:,:,ip); J=sc.J0(:,:,ip);
 Kg=K-pa.background.stiffness-J.'*diag(sc.k_eq(ip,:))*J;
 Ks=pa.background.stiffness+Kg0+J0.'*diag(sc.k_eq(ip,:))*J0;
 kmats={K0,Ks,K-Kg};cmats={C0,C0,C};bmats={B0,B0,B};mmats={M0,M0,M};
 fullfn=sort(sqrt(real(eig((K+K')/2,(M+M')/2)))/(2*pi));
 for v=1:3
  er=zeros(size(f));den=er;
  for j=1:numel(f)
   s=1i*2*pi*f(j); Sf=Dy\((s*s*M+s*C+K)\B)*Du;
   Sv=Dy\((s*s*mmats{v}+s*cmats{v}+kmats{v})\bmats{v})*Du;
   er(j)=norm(Sv-Sf,'fro')^2;den(j)=norm(Sf,'fro')^2;
  end
  fn=sort(sqrt(real(eig((kmats{v}+kmats{v}')/2,(mmats{v}+mmats{v}')/2)))/(2*pi));
  rr=rr+1;labels{rr}=names{v};values(rr,:)=[sc.common_preload(ip),100*sqrt(trapz(f,er)/trapz(f,den)),max(abs(fn-fullfn)),100*max(abs(fn./fullfn-1)),norm(Kg,'fro')/norm(K,'fro')*100];
 end
end
T=table(string(labels),values(:,1),values(:,2),values(:,3),values(:,4),values(:,5),'VariableNames',{'Variant','Preload_N','SecondaryPathDeviation_percent','MaxModalDeviation_Hz','MaxModalDeviation_percent','GeometricStiffnessShare_percent'});
out=fullfile(root,'results');if ~isfolder(out),mkdir(out);end
writetable(T,fullfile(out,'matched_model_omission_study.csv'));
for v=1:3
 rows=strcmp(labels,names{v});a=values(rows,:);fprintf('%s: max path %.6f%%; max modal %.6f Hz (%.6f%%)\n',names{v},max(a(:,2)),max(a(:,3)),max(a(:,4)));
end
save(fullfile(out,'matched_model_omission_study.mat'),'T','f','i0','names');
