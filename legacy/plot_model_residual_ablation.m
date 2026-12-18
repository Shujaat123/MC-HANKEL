function plot_model_residual_ablation(summary,sources,rates,snrs, ...
    output_base,resolution)
%PLOT_MODEL_RESIDUAL_ABLATION Compare physics residual of standard/proposed.
style=figure_style_settings();
methods={'Standard 3D ALOHA','Proposed MC-Hankel'};
fig=figure('Color','w','Units','pixels','Position',[20 20 1350 560]);
t=tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for s=1:numel(sources)
    ax=nexttile(t); hold(ax,'on');
    entries={};
    for q=1:numel(snrs)
        for m=1:numel(methods)
            values=nan(size(rates));
            for r=1:numel(rates)
                idx=strcmp(summary.Source,sources(s).id) & ...
                    same_snr(summary.SNRdB,snrs(q)) & ...
                    summary.RequestedSamplingPercent==100*rates(r) & ...
                    strcmp(summary.Method,methods{m});
                if any(idx), values(r)=summary.ModelResidualMean(find(idx,1)); end
            end
            line_style='-'; if ~isinf(snrs(q)), line_style='--'; end
            semilogy(ax,100*rates,max(values,realmin),line_style, ...
                'LineWidth',style.curve_line_width,'Marker',choose_marker(m), ...
                'MarkerSize',style.marker_size);
            entries{end+1}=sprintf('%s, %s',methods{m},snr_short(snrs(q))); %#ok<AGROW>
        end
    end
    grid(ax,'on'); box(ax,'on');
    set(ax,'FontName',style.font_name,'FontSize',style.font.tick, ...
        'LineWidth',style.axes_line_width,'TickDir',style.tick_direction);
    xlabel(ax,'Measured Fourier coefficients (%)','FontName',style.font_name, ...
        'FontSize',style.font.label);
    ylabel(ax,'Relative Maxwell-model residual','FontName',style.font_name, ...
        'FontSize',style.font.label);
    title(ax,sources(s).short_name,'FontWeight','bold','FontName',style.font_name, ...
        'FontSize',style.font.panel_title);
    xticks(ax,100*rates);
    if s==2
        legend(ax,entries,'Location','eastoutside','FontName',style.font_name, ...
            'FontSize',style.font.legend);
    end
end
title(t,'Ablation: source-model consistency','FontWeight','bold', ...
    'FontName',style.font_name,'FontSize',style.font.main_title);
exportgraphics(fig,[output_base '.png'],'Resolution',resolution);
exportgraphics(fig,[output_base '.pdf'],'ContentType','vector');
close(fig);
end
function marker=choose_marker(index)
if index==1, marker='^'; else, marker='d'; end
end
function idx=same_snr(values,target)
if isinf(target), idx=isinf(values); else, idx=values==target; end
end
function out=snr_short(snr_db)
if isinf(snr_db), out='clean'; else, out=sprintf('%g dB',snr_db); end
end
