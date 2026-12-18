function plot_model_consistent_metrics(summary,sources,rates,snrs, ...
    output_base,resolution)
%PLOT_MODEL_CONSISTENT_METRICS Full-volume PSNR and SSIM curves.
style=figure_style_settings();
methods={'Subsampled','L1-CS','Standard 3D ALOHA','Proposed MC-Hankel'};
markers={'o','s','^','d'};
fig=figure('Color','w','Units','pixels','Position',[20 20 1550 980]);
t=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for metric_index=1:2
    if metric_index==1
        metric='PSNRdB'; ylabel_text='Full-volume PSNR (dB)';
    else
        metric='SSIM'; ylabel_text='Tri-planar SSIM';
    end
    for s=1:numel(sources)
        ax=nexttile(t,(metric_index-1)*2+s); hold(ax,'on');
        legend_entries={};
        for q=1:numel(snrs)
            for m=1:numel(methods)
                means=nan(size(rates)); lows=means; highs=means;
                for r=1:numel(rates)
                    idx=strcmp(summary.Source,sources(s).id) & ...
                        same_snr(summary.SNRdB,snrs(q)) & ...
                        summary.RequestedSamplingPercent==100*rates(r) & ...
                        strcmp(summary.Method,methods{m});
                    if any(idx)
                        row=summary(find(idx,1),:);
                        means(r)=row.([metric 'Mean']);
                        lows(r)=row.([metric 'CI95Low']);
                        highs(r)=row.([metric 'CI95High']);
                    end
                end
                line_style='-';
                if ~isinf(snrs(q)), line_style='--'; end
                errorbar(ax,100*rates,means,means-lows,highs-means, ...
                    'LineStyle',line_style,'Marker',markers{m}, ...
                    'LineWidth',style.curve_line_width, ...
                    'MarkerSize',style.marker_size);
                legend_entries{end+1}=sprintf('%s, %s',methods{m},snr_short(snrs(q))); %#ok<AGROW>
            end
        end
        grid(ax,'on'); box(ax,'on');
        set(ax,'FontName',style.font_name,'FontSize',style.font.tick, ...
            'LineWidth',style.axes_line_width,'TickDir',style.tick_direction);
        xticks(ax,100*rates);
        xlabel(ax,'Measured Fourier coefficients (%)', ...
            'FontName',style.font_name,'FontSize',style.font.label);
        ylabel(ax,ylabel_text,'FontName',style.font_name,'FontSize',style.font.label);
        title(ax,sources(s).short_name,'FontWeight','bold', ...
            'FontName',style.font_name,'FontSize',style.font.panel_title);
        if metric_index==1 && s==2
            legend(ax,legend_entries,'Location','eastoutside', ...
                'FontName',style.font_name,'FontSize',style.font.legend);
        end
    end
end
title(t,'Full-volume quantitative comparison','FontName',style.font_name, ...
    'FontWeight','bold','FontSize',style.font.main_title);
exportgraphics(fig,[output_base '.png'],'Resolution',resolution);
exportgraphics(fig,[output_base '.pdf'],'ContentType','vector');
close(fig);
end
function idx=same_snr(values,target)
if isinf(target), idx=isinf(values); else, idx=values==target; end
end
function out=snr_short(snr_db)
if isinf(snr_db), out='clean'; else, out=sprintf('%g dB',snr_db); end
end
