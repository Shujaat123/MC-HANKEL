function plot_model_consistent_qualitative(Q,sources,rate,snrs,spatial_axis, ...
    axis_limits,output_base,resolution)
%PLOT_MODEL_CONSISTENT_QUALITATIVE 4-by-5 comparison figure.
style=figure_style_settings();
labels={'Fully sampled','Subsampled','L1-CS', ...
    'Standard 3D ALOHA','Proposed MC-Hankel'};
num_rows=numel(sources)*numel(snrs);
fig=figure('Color','w','Units','pixels','Position',[20 20 2050 1500]);
t=tiledlayout(num_rows,5,'TileSpacing','compact','Padding','compact');
last_ax=[];
row=0;
for s=1:numel(sources)
    for q=1:numel(snrs)
        row=row+1;
        key=condition_key(snrs(q),rate);
        stack=Q.(sources(s).id).(key);
        display_scale=max(stack(:,:,1),[],'all');
        if display_scale<=0, display_scale=1; end
        stack=stack/display_scale;
        for method=1:5
            ax=nexttile(t);
            imagesc(ax,spatial_axis,spatial_axis,stack(:,:,method));
            axis(ax,'image');
            set(ax,'YDir','normal','FontName',style.font_name, ...
                'FontSize',style.font.tick,'LineWidth',style.axes_line_width, ...
                'TickDir',style.tick_direction,'Box','on');
            colormap(ax,parula); caxis(ax,[0 1]);
            xlim(ax,axis_limits); ylim(ax,axis_limits);
            xticks(ax,[-0.4 0 0.4]); yticks(ax,[-0.4 0 0.4]);
            if row==1
                title(ax,labels{method},'FontWeight','bold', ...
                    'FontName',style.font_name,'FontSize',style.font.panel_title);
            end
            if method==1
                ylabel(ax,sprintf('%s\n%s',sources(s).id,snr_label(snrs(q))), ...
                    'FontWeight','bold','FontName',style.font_name, ...
                    'FontSize',style.font.row_label);
            else
                set(ax,'YTickLabel',[]);
            end
            if row==num_rows
                xlabel(ax,'x_1','FontName',style.font_name, ...
                    'FontSize',style.font.label);
            else
                set(ax,'XTickLabel',[]);
            end
            last_ax=ax;
        end
    end
end
cb=colorbar(last_ax); cb.Layout.Tile='east';
cb.FontName=style.font_name; cb.FontSize=style.font.color_tick;
cb.Label.String='Normalized |J|';
cb.Label.FontName=style.font_name; cb.Label.FontSize=style.font.color_label;
title(t,sprintf('Model-consistent 3D structured-Hankel completion at %d%% measurements', ...
    round(100*rate)),'FontName',style.font_name,'FontWeight','bold', ...
    'FontSize',style.font.main_title);
exportgraphics(fig,[output_base '.png'],'Resolution',resolution);
exportgraphics(fig,[output_base '.pdf'],'ContentType','vector');
close(fig);
end

function key=condition_key(snr_db,rate)
if isinf(snr_db), prefix='clean'; else, prefix=sprintf('snr%d',round(snr_db)); end
key=sprintf('%s_r%d',prefix,round(100*rate));
end
function label=snr_label(snr_db)
if isinf(snr_db), label='Without noise'; else, label=sprintf('%g dB AWGN',snr_db); end
end
