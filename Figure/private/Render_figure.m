function f=Render_figure(name)
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
template=fullfile(root,'Figure','Templates',[name '.fig']);
saved=load(template,'-mat','hgS_070000');
f=openfig(template,'new','invisible');
f.Position=saved.hgS_070000.properties.Position;
for h=findall(f,'Type','line')'
    binding=h.UserData;
    if ~isstruct(binding) || ~isfield(binding,'source'), continue; end
    z=load(fullfile(root,'Result',[binding.source '.mat'])); r=z.result;
    if strcmp(binding.role,'sca_iteration')
        y=r.(binding.component); x=0:numel(y)-1;
    elseif strcmp(binding.role,'sca_time')
        x=r.time; y=r.CSR;
    elseif strcmp(binding.role,'beam')
        x=binding.sampleAngles;
        F=r.F;
        if isfield(r,'RF'), F=r.RF*r.D; end
        A=exp(1i*pi*(0:r.system.Nt-1)'*sind(x))/sqrt(r.system.Nt);
        y=10*log10(sum(abs(A'*F).^2,2)).';
    elseif strcmp(binding.source,'FDBF')
        x=[r.info.iter];
        switch binding.role
            case 'csr', y=r.rate;
            case 'covert', y=sqrt(r.system.L)/2*r.constraintValues.Covertness;
            case 'sensing', y=r.constraintValues.Sen(binding.component,:);
            case 'rate', y=r.constraintValues.Com(binding.component,:);
        end
    elseif strcmp(binding.role,'inner')
        y=-r.innerObjectives{1}; x=0:numel(y)-1;
    else
        x=[r.history.iteration];
        if strcmp(binding.role,'csr'), y=[r.history.CSR]; else, y=[r.history.coupling]; end
    end
    h.XData=x; h.YData=y;
    h.MarkerIndices=binding.markers;
    if strcmp(binding.role,'sca_time') && ~isempty(binding.markers)
        h.MarkerIndices=unique(round(linspace(1,numel(x),numel(binding.markers))));
    end
    if ~isempty(h.MarkerIndices) && isequal(h.MarkerIndices,1:numel(h.MarkerIndices))
        h.MarkerIndices=1:numel(x);
    end
end
style=f.UserData.legendStyle;
if ~isempty(style)
    labels=style.String; style=rmfield(style,'String');
    axesList=findall(f,'Type','axes');
    [~,i]=max(arrayfun(@(a)prod(a.Position(3:4)),axesList)); main=axesList(i);
    lines=findall(main,'Type','line'); handles=gobjects(1,numel(labels));
    for k=1:numel(labels)
        h=lines(arrayfun(@(p)strcmp(p.DisplayName,labels{k}) && ~isempty(p.XData),lines));
        assert(isscalar(h),'Missing plotted legend series: %s',labels{k});
        handles(k)=h;
    end
    q=legend(main,handles,labels,'AutoUpdate','off');
    set(q,style);
end
set(f,'Visible','on','HandleVisibility','on','MenuBar','figure','ToolBar','figure');
drawnow;
if ~isempty(style), q.Position=style.Position; end
drawnow;
output=fullfile(root,'Figure',name);
savefig(f,[output '.fig']);
print(f,[output '.eps'],'-depsc2','-painters');
exportgraphics(f,[output '.png'],'Resolution',180);
end
