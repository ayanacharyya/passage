'''
    Filename: make_sfms_bins.py
    Notes: Bins the SFR-mass plane in various ways, for testing to decide which type of binning has the best optimisation between more bins and more galaxies per bin
    Author : Ayan
    Created: 30-01-26
    Example: run make_sfms_bins.py --field Par028 --overplot_literature --overplot_passage
             run make_sfms_bins.py --field Par028
             run make_sfms_bins.py --system ssd --do_all_fields
             run make_sfms_bins.py --system ssd --do_all_fields --cut_z_flag 4 --overplot_passage --overplot_literature --nocolorbar --include_cosmos2020
             run make_sfms_bins.py --system ssd --do_all_fields --cut_z_flag 4 --overplot_passage --overplot_literature --annotate_bins
             run make_sfms_bins.py --system ssd --do_all_fields --cut_z_flag 4 --overplot_passage --overplot_literature --annotate_bins --zcut 1,1.65
'''

from header import *
from util import *
from make_passage_plots import plot_SFMS_Popesso23, plot_SFMS_Shivaei15, plot_SFMS_Whitaker14, plot_SFMS_PASSAGE, get_SFMS_Popesso23, get_SFMS_Shivaei15, get_SFMS_Whitaker14
from plot_passage_pie import read_passage_spreadsheet

start_time = datetime.now()

# --------------------------------------------------------------------------------------------------------------------
def make_heatmap_patches(ax, df, quant, args, xcolname='log_mass_bin', ycolname='log_sfr_bin', cmap='viridis', hide_xaxis=False, hide_yaxis=False, hide_cbar=False, cmin=None, cmax=None, clabel='', ncbins=4):
    '''
    Makes heatmap from a dataframe, using patches, and annotates based on another pivot table, onto a given axis handle
    Returns axis handle
    '''
    if 'm_min' not in df:
        try:
            df['m_min'] = df[xcolname].array.left
            df['m_max'] = df[xcolname].array.right

            df['s_min'] = df[ycolname].array.left
            df['s_max'] = df[ycolname].array.right
        except:
            df['m_min'] = pd.IntervalIndex(df[xcolname]).left
            df['m_max'] = pd.IntervalIndex(df[xcolname]).right

            df['s_min'] = pd.IntervalIndex(df[ycolname]).left
            df['s_max'] = pd.IntervalIndex(df[ycolname]).right
    
    # -----------defining vertices for bins-------------
    patches, values = [], []
    for _, row in df.iterrows():
        vertices = [(row['m_min'], row['s_min']), (row['m_max'], row['s_min']), (row['m_max'], row['s_max']), (row['m_min'], row['s_max'])]
        patches.append(Polygon(vertices, closed=True))
        values.append(row[quant])

    if args.nocolorbar:
        p = PatchCollection(patches, facecolor='lightgrey', edgecolor='w', alpha=0.8)
    else:
        p = PatchCollection(patches, cmap=cmap, edgecolors='w', alpha=0.8)
        p.set_array(np.array(values))
        p.set_clim(vmin=cmin, vmax=cmax)
    ax.add_collection(p)

    # --------annotate at the center of each patch------------
    for i, row in df.iterrows():
        if row[quant] > 0:
            cx = (row['m_min'] + row['m_max']) / 2
            cy = (row['s_min'] + row['s_max']) / 2
            if args.annotate_bins: ax.text(cx, cy, int(row[quant]), color='k', ha='center', va='center', fontsize=args.fontsize / args.fontfactor, fontweight='bold')
    
    # --------annotating axis borders-----------------
    ax.set_xlim(df['m_min'].min() -0.2, df['m_max'].max() + 0.2)
    ax.set_ylim(df['s_min'].min() -0.2, df['s_max'].max()+ 0.2)

    if hide_xaxis:
        ax.tick_params(axis='x', which='major', labelsize=args.fontsize, labelbottom=False)
    else:
        ax.set_xlabel(r'$\log$ Stellar Mass [M$_\odot$]', fontsize=args.fontsize)
        ax.tick_params(axis='x', which='major', labelsize=args.fontsize, labelbottom=True)

    if hide_yaxis:
        ax.tick_params(axis='y', which='major', labelsize=args.fontsize, labelleft=False)
    else:
        if args.bin_by_sfh or args.bin_by_sfh_mass:
            ax.set_ylabel(r'$\Delta t_{form,90-50}$ / $\Delta t_{form,50-10}$', fontsize=args.fontsize)
        else:
            ax.set_ylabel(r'$\log$ SFR [M$_\odot$/yr]', fontsize=args.fontsize)            
        ax.tick_params(axis='y', which='major', labelsize=args.fontsize, labelleft=True)

    # ---------annotating colorbar------------
    if not hide_cbar and not args.nocolorbar:
        if cmin is None: cmin = df[quant].min()
        if cmax is None: cmax = df[quant].max()
        norm = mplcolors.Normalize(vmin=cmin, vmax=cmax)

        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cbar = plt.colorbar(sm, ax=ax, label=clabel)
        cbar.set_label(clabel, fontsize=args.fontsize)
        cbar.ax.tick_params(labelsize=args.fontsize)
        cbar.locator = ticker.MaxNLocator(integer=False, nbins=ncbins)#, prune='both')
        cbar.update_ticks()
    
    # ----seaborn heatmaps hide axis edges by default-------
    for this_ax in [ax]:
        for spine in this_ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(1.)
            #spine.set_edgecolor('black')

    return ax

# --------------------------------------------------------------------------------------------------------------------
def make_heatmap_vorbin(ax, df, bin_summary, centers_scaled, scaling, quant, args, method_text='_voronoi', cmap='viridis', hide_xaxis=False, hide_yaxis=False, hide_cbar=False, cmin=None, cmax=None, clabel='', ncbins=4):
    '''
    Makes heatmap from a dataframe that has been Voronoi binned, using patches, and annotates based on another pivot table, onto a given axis handle
    Returns axis handle
    '''
    # ---------obtaining voronoi bin properties---------
    mean, std = scaling
    #centers = (centers_scaled * std) + mean
    #vor_orig_units = Voronoi(centers)
    #voronoi_plot_2d(vor_orig_units, ax=ax, show_vertices=False, show_points=False, line_colors='k', line_width=1)

    # --------adding 4 points very far away in scaled space, to handle infinite patches-------
    buffer = 100
    dummy_points = np.array([[buffer, buffer], [buffer, -buffer], [-buffer, buffer], [-buffer, -buffer]])
    points_for_vor = np.vstack([centers_scaled, dummy_points])
    vor = Voronoi(points_for_vor)

    # -----------defining vertices, for annotating and color-coding the bins-------------
    patches, values = [], []

    for index, row in bin_summary.iterrows():
        bin_id = int(row[f'bin_id{method_text}'])
        region_idx = vor.point_region[bin_id] # vor.point_region maps the index of the generator point to the index of the region
        vertex_indices = vor.regions[region_idx]
        
        if -1 not in vertex_indices and len(vertex_indices) > 0:
            verts_scaled = vor.vertices[vertex_indices]
            verts = (verts_scaled * std) + mean # Rescale vertices back to physical units
            
            patches.append(Polygon(verts, closed=True))
            values.append(bin_summary.iloc[index][quant])
            if args.annotate_bins: ax.text(row['m_center'], row['s_center'], int(row[quant]), color='k' if int(row[quant]) > 30 else 'w', ha='center', va='center', fontsize=args.fontsize / args.fontfactor, fontweight='bold') # Annotate: Place text at the physical center of the bin
        else:
            pass    
    
    p = PatchCollection(patches, cmap=cmap, edgecolors='w', alpha=0.8)
    p.set_array(np.array(values))
    p.set_clim(vmin=cmin, vmax=cmax)
    ax.add_collection(p)
 
    # --------annotating axis borders-----------------
    ax.set_xlim(log_mass_bins.min() -0.2, log_mass_bins.max() + 0.2)
    ax.set_ylim(log_sfr_bins.min() -0.2, log_sfr_bins.max()+ 0.2)

    if hide_xaxis:
        ax.tick_params(axis='x', which='major', labelsize=args.fontsize, labelbottom=False)
    else:
        ax.set_xlabel(r'$\log$ Stellar Mass [M$_\odot$]', fontsize=args.fontsize)
        ax.tick_params(axis='x', which='major', labelsize=args.fontsize, labelbottom=True)

    if hide_yaxis:
        ax.tick_params(axis='y', which='major', labelsize=args.fontsize, labelleft=False)
    else:
        ax.set_ylabel(r'$\log$ SFR [M$_\odot$/yr]', fontsize=args.fontsize)
        ax.tick_params(axis='y', which='major', labelsize=args.fontsize, labelleft=True)

    # ---------annotating colorbar------------
    if not hide_cbar:
        if cmin is None: cmin = df[quant].min()
        if cmax is None: cmax = df[quant].max()
        norm = mplcolors.Normalize(vmin=cmin, vmax=cmax)

        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cbar = plt.colorbar(sm, ax=ax, label=clabel)
        cbar.set_label(clabel, fontsize=args.fontsize)
        cbar.ax.tick_params(labelsize=args.fontsize)
        cbar.locator = ticker.MaxNLocator(integer=False, nbins=ncbins)#, prune='both')
        cbar.update_ticks()
    
    return ax

# --------------------------------------------------------------------------------------------------------------------
def make_heatmap_distance(ax, df, sfms, quant, args, method_text='_distance', cmap='viridis', hide_xaxis=False, hide_yaxis=False, hide_cbar=False, cmin=None, cmax=None, clabel='', ncbins=4):
    '''
    Makes heatmap from a dataframe that has been binned by distance from the SFMS, using patches, and annotates based on another pivot table, onto a given axis handle
    Returns axis handle
    '''
    # ---------obtaining sfms function and color mappable---------
    sfms_func = args.sfms_func
    norm = mplcolors.Normalize(vmin=cmin, vmax=cmax)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
   
    # -----------defining vertices, for annotating and color-coding the bins-------------
    for index, row in df.iterrows():
        interval = row[f'bin_intervals{method_text}']
        #m_grid = np.linspace(row['log_mass_min'], row['log_mass_max'], 50)
        m_grid = np.linspace(row[f'mass_intervals{method_text}'].left, row[f'mass_intervals{method_text}'].right, 50)
        sfms_line = sfms_func(m_grid)
        
        color = 'lightgrey' if args.nocolorbar else sm.to_rgba(row[quant])
        ax.fill_between(m_grid, sfms_line + interval.left, sfms_line + interval.right, color=color, alpha=0.6, edgecolor='k', lw=0.5)
        
        s_center = sfms_func(row['log_mass_median']) + (interval.left + interval.right) / 2
        if args.annotate_bins: ax.text(row['log_mass_median'], s_center, int(row[quant]), color='k', ha='center', va='center', fontsize=args.fontsize / args.fontfactor, fontweight='bold', rotation=45)
 
    # --------annotating axis borders-----------------
    ax.set_xlim(log_mass_bins.min() -0.2, log_mass_bins.max() + 0.2)
    ax.set_ylim(log_sfr_bins.min() -0.2, log_sfr_bins.max()+ 0.2)

    if hide_xaxis:
        ax.tick_params(axis='x', which='major', labelsize=args.fontsize, labelbottom=False)
    else:
        ax.set_xlabel(r'$\log$ Stellar Mass [M$_\odot$]', fontsize=args.fontsize)
        ax.tick_params(axis='x', which='major', labelsize=args.fontsize, labelbottom=True)

    if hide_yaxis:
        ax.tick_params(axis='y', which='major', labelsize=args.fontsize, labelleft=False)
    else:
        ax.set_ylabel(r'$\log$ SFR [M$_\odot$/yr]', fontsize=args.fontsize)
        ax.tick_params(axis='y', which='major', labelsize=args.fontsize, labelleft=True)

    # ---------annotating colorbar------------
    if not hide_cbar and not args.nocolorbar:
        if cmin is None: cmin = df[quant].min()
        if cmax is None: cmax = df[quant].max()
        norm = mplcolors.Normalize(vmin=cmin, vmax=cmax)

        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cbar = plt.colorbar(sm, ax=ax, label=clabel)
        cbar.set_label(clabel, fontsize=args.fontsize)
        cbar.ax.tick_params(labelsize=args.fontsize)
        cbar.locator = ticker.MaxNLocator(integer=False, nbins=ncbins)#, prune='both')
        cbar.update_ticks()
    
    return ax

# --------------------------------------------------------------------------------------------------------------------
def make_scattermap_sfh(ax, df, args, method_text='_sfh', cmap='viridis', hide_xaxis=False, hide_yaxis=False, hide_cbar=False, clabel='', ncbins=4):
    '''
    Makes heatmap from a dataframe that has been binned by distance from the SFMS, using patches, and annotates based on another pivot table, onto a given axis handle
    Returns axis handle
    '''
    bin_list = list(pd.unique(df[f'bin_intervals{method_text}']))
    sorted_bins = sorted(bin_list)
    midpoints = [b.mid for b in sorted_bins]
    norm = mplcolors.Normalize(vmin=min(midpoints), vmax=max(midpoints))
    cmap = plt.get_cmap(cmap)
    bin_colors = [cmap(norm(m)) for m in midpoints]
    
    for index2, this_bin in enumerate(bin_list):
        df_sub = df[df[f'bin_intervals{method_text}'] == this_bin]
        ax.scatter(df_sub['log_mass'], df_sub['log_sfr'], s=10, c=bin_colors[index2], lw=0.1, edgecolors='k')
 
    # --------annotating axis borders-----------------
    ax.set_xlim(log_mass_bins.min() -0.2, log_mass_bins.max() + 0.2)
    ax.set_ylim(log_sfr_bins.min() -0.2, log_sfr_bins.max()+ 0.2)

    if hide_xaxis:
        ax.tick_params(axis='x', which='major', labelsize=args.fontsize, labelbottom=False)
    else:
        ax.set_xlabel(r'$\log$ Stellar Mass [M$_\odot$]', fontsize=args.fontsize)
        ax.tick_params(axis='x', which='major', labelsize=args.fontsize, labelbottom=True)

    if hide_yaxis:
        ax.tick_params(axis='y', which='major', labelsize=args.fontsize, labelleft=False)
    else:
        ax.set_ylabel(r'$\log$ SFR [M$_\odot$/yr]', fontsize=args.fontsize)
        ax.tick_params(axis='y', which='major', labelsize=args.fontsize, labelleft=True)

    # ---------annotating colorbar------------
    if not hide_cbar:
        divider = make_axes_locatable(ax)
        cax = divider.append_axes('right', size='2%', pad=0.02)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cbar = plt.colorbar(sm, ax=ax, label=clabel, cax=cax)
        cbar.set_label(clabel, fontsize=args.fontsize)
        cbar.ax.tick_params(labelsize=args.fontsize)
        cbar.locator = ticker.MaxNLocator(integer=False, nbins=ncbins)
        cbar.update_ticks()

        cbar.ax.yaxis.set_ticks_position('left')
        cbar.ax.yaxis.set_label_position('left')
    
    return ax

# --------------------------------------------------------------------------------------------------------------------
def plot_SFMS_bins(df, methods, method_texts, args, scaling=None, centers_scaled=None, bin_summary=None, sfms='Popesso23'):
    '''
    Makes a nice heatmap (with patches) of stacked integrated metallicities and metallicity gradients
    Returns figure handle
    '''
    cmap, cmin, cmax, ncbins, clabel ='viridis', 0, 50, 4, 'Number of galaxies'
    ncol = len(methods)
    
    # -----------------setup the figure---------------
    fig, axes = plt.subplots(1, ncol, figsize=(5.2 * ncol, 5.), sharex=True, sharey=True, layout='constrained')
    axes = np.atleast_1d(axes)
    
    # ---------plot the heatmaps-------------------
    for index, method in enumerate(methods):
        if 'voronoi' in method:
            axes[index] = make_heatmap_vorbin(axes[index], df, bin_summary, centers_scaled, scaling, 'n_galaxies', args, method_text=method_texts[index], cmap=cmap, hide_cbar=True, hide_yaxis=index, cmin=cmin, cmax=cmax)
        elif 'sfh_mass' in method:
            groupby_cols = [f'bin_intervals{method_texts[index]}', f'mass_intervals{method_texts[index]}']
            df_sub = df.groupby(groupby_cols).agg(n_galaxies=('log_mass', 'size'), log_mass_min=('log_mass', 'min'), log_mass_max=('log_mass', 'max'), log_mass_median=('log_mass', 'median')).reset_index()
            df_sub = df_sub.dropna(subset=groupby_cols)
            df_sub = df_sub[df_sub['n_galaxies'] > 0]
            axes[index] = make_heatmap_patches(axes[index], df_sub, 'n_galaxies', args, xcolname=f'mass_intervals{method_texts[index]}', ycolname=f'bin_intervals{method_texts[index]}', cmap=cmap, hide_cbar=True, hide_yaxis=index, cmin=cmin, cmax=cmax)
        elif 'sfh' in method:
            df_sub = df.groupby(f'bin_intervals{method_texts[index]}').agg(n_galaxies=('log_mass', 'size'), log_mass_min=('log_mass', 'min'), log_mass_max=('log_mass', 'max'), log_mass_median=('log_mass', 'median')).reset_index()
            df_sub = df_sub[df_sub['n_galaxies'] > 0]
            axes[index] = make_heatmap_patches(axes[index], df_sub, 'n_galaxies', args, xcolname=f'mass_intervals{method_texts[index]}', ycolname=f'bin_intervals{method_texts[index]}', cmap=cmap, hide_cbar=True, hide_yaxis=index, cmin=cmin, cmax=cmax)
        elif 'distance_mass' in method:
            groupby_cols = [f'bin_intervals{method_texts[index]}', f'mass_intervals{method_texts[index]}']
            df_sub = df.groupby(groupby_cols).agg(n_galaxies=('log_mass', 'size'), log_mass_min=('log_mass', 'min'), log_mass_max=('log_mass', 'max'), log_mass_median=('log_mass', 'median')).reset_index()
            df_sub = df_sub.dropna(subset=groupby_cols)
            df_sub = df_sub[df_sub['n_galaxies'] > 0]
            axes[index] = make_heatmap_distance(axes[index], df_sub, sfms, 'n_galaxies', args, method_text=method_texts[index], cmap=cmap, hide_cbar=True, hide_yaxis=index, cmin=cmin, cmax=cmax)
        elif 'distance' in method:
            df_sub = df.groupby(f'bin_intervals{method_texts[index]}').agg(n_galaxies=('log_mass', 'size'), log_mass_min=('log_mass', 'min'), log_mass_max=('log_mass', 'max'), log_mass_median=('log_mass', 'median')).reset_index()
            df_sub = df_sub.dropna(subset=[f'bin_intervals{method_texts[index]}'])
            df_sub = df_sub[df_sub['n_galaxies'] > 0]
            axes[index] = make_heatmap_distance(axes[index], df_sub, sfms, 'n_galaxies', args, method_text=method_texts[index], cmap=cmap, hide_cbar=True, hide_yaxis=index, cmin=cmin, cmax=cmax)
        else:
            df_sub = df.groupby(f'bin_intervals{method_texts[index]}').size().reset_index(name='n_galaxies')
            df_sub[['log_mass_bin', 'log_sfr_bin']] = pd.DataFrame(df_sub[f'bin_intervals{method_texts[index]}'].tolist(), index=df_sub.index)
            axes[index] = make_heatmap_patches(axes[index], df_sub, 'n_galaxies', args, xcolname=f'log_mass_bin', ycolname=f'log_sfr_bin', cmap=cmap, hide_cbar=True, hide_yaxis=index, cmin=cmin, cmax=cmax)
        #axes[index].text(0.05, 0.95, f'{method}', ha='left', va='top', c='k', fontsize=args.fontsize, transform=axes[index].transAxes)
        axes[index].set_aspect('auto')

        # ----------over-plotting data and theoretical diagrams----------
        if args.overplot_passage:
            if 'sfh' in method:
                axes[index].scatter(df['log_mass'], df['delta_tform_ratio'], s=5, c='w', lw=1, edgecolors='sienna', label='Huberty+26' if args.do_all_fields else f'{args.field}') # overplot PASSAGE galaxies (integrated stellar mass-SFR)            
            else:
                axes[index].scatter(df['log_mass'], df['log_sfr'], s=5, c='w', lw=1, edgecolors='sienna', label='Huberty+26' if args.do_all_fields else f'{args.field}') # overplot PASSAGE galaxies (integrated stellar mass-SFR)
                axes[index].errorbar(df['log_mass'], df['log_sfr'], yerr=df['log_sfr_u'], xerr=df['log_mass_u'], fmt='none', c='k', lw=1, zorder=-5) # overplot PASSAGE galaxies (integrated stellar mass-SFR)
            if index == 0: axes[index].legend(fontsize=args.fontsize / args.fontfactor, loc='lower right')

        if args.overplot_literature:
            axes[index] = plot_SFMS_Shivaei15(axes[index], color='royalblue')
            if sfms == 'Whitaker14': axes[index] = plot_SFMS_Whitaker14(axes[index], 2, color='crimson')
            elif sfms == 'Shivaei15': axes[index] = plot_SFMS_Shivaei15(axes[index], color='royalblue')
            elif sfms == 'Popesso23': axes[index] = plot_SFMS_Popesso23(axes[index], 2, color='darkgoldenrod')
            #elif sfms == 'Popesso23': axes[index] = plot_SFMS_Popesso23(axes[index], 3, color='royalblue')
            elif sfms == 'PASSAGE': axes[index] = plot_SFMS_PASSAGE(axes[index], args.sfms_func, color='darkgoldenrod')
            else: raise ValueError(f'Method {sfms} not found in the list of available SFMS literature methods: Whitaker14, Shivaei15, Popesso23')
            if index == 0: axes[index].legend(fontsize=args.fontsize / args.fontfactor, loc='lower right')

    # ---------annotating colorbar------------
    if not args.nocolorbar:
        norm = mplcolors.Normalize(vmin=cmin, vmax=cmax)
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)

        cbar = fig.colorbar(sm, ax=axes, location='top', shrink=0.95, pad=0.01, aspect=60)
        cbar.set_label(clabel, fontsize=args.fontsize, labelpad=5)    
        cbar.ax.tick_params(labelsize=args.fontsize)
        cbar.locator = ticker.MaxNLocator(integer=False, nbins=ncbins)#, prune='both')
        cbar.update_ticks()

    plt.show(block=False)

    return fig

# --------------------------------------------------------------------------------------------------------------------
def plot_MEx(df, args, mass_col='log_mass', df_agn=None, size=20, df_llim=None, df_ulim=None):
    '''
    Plots the mass-excitation diagram given a dataframe with list of objects and properties
    Returns figure handle
    '''
    print(f'Plotting mass-excitation diagram...')
    # ----------setting up the diagram----------
    fig, ax = plt.subplots(1, figsize=(6, 5))
    fig.subplots_adjust(left=0.1, right=0.88, bottom=0.12, top=0.99)

    # ---------making plot--------------
    p = ax.scatter(df[mass_col], df['O3Hb'], c=df['redshift'], marker='o', s=size, edgecolor='k', lw=0.5, cmap='Greens', vmin=0.8, vmax=2.8) 
    ax.errorbar(df[mass_col], df['O3Hb'], yerr=df['O3Hb_u'], c='gray', fmt='none', lw=1, alpha=0.8, zorder=-15)
    if mass_col + '_u' in df: ax.errorbar(df[mass_col], df['O3Hb'], xerr=df[mass_col + '_u'], c='gray', fmt='none', lw=1, alpha=0.5)

    if df_llim is not None:
        ax.errorbar(df_llim[mass_col], df_llim['O3Hb'], yerr=0.15, lolims=True, fmt='none', color='k', ecolor='k', capsize=0, elinewidth=1., zorder=-3)

    if df_ulim is not None:
        ax.errorbar(df_ulim[mass_col], df_ulim['O3Hb'], yerr=0.15, uplims=True, fmt='none', color='k', ecolor='k', capsize=0, elinewidth=1., zorder=-3)

    if df_agn is not None:
        ax.scatter(df_agn[mass_col], df_agn['O3Hb'], c='w', marker='o', s=2 * size, edgecolor='r', lw=2, zorder=-5) # puts red circles around AGN objects

   # ---------annotate axes and save figure-------
    xlim = [log_mass_bins.min() - 0.2, log_mass_bins.max() + 0.2]
    ylim = [-0.5, 2]
    ax = annotate_axes(ax, r'log M$_*$/M$_{\odot}$', r'log [O III] $\lambda$5007/H$\beta$', xlim=xlim, ylim=ylim, args=args, p=p, hide_cbar=False, clabel='Redshift', hide_cbar_ticks=False)

    # ---------adding literature lines from Juneau+2014 (https://iopscience.iop.org/article/10.1088/0004-637X/788/1/88/pdf)----------
    x = np.linspace(ax.get_xlim()[0], ax.get_xlim()[1], 100)
    y_up = np.piecewise(x, [x <= 10, x > 10], [lambda x: (0.375 / (x - 10.5)) + 1.14, lambda x: np.poly1d([410.24, -109.333, 9.71731, -0.288244][::-1])(x)]) # J14 eq 1
    y_lo = np.piecewise(x, [x <= 9.6, x > 9.6], [lambda x: (0.375 / (x - 10.5)) + 1.14, lambda x: np.poly1d([352.066, -93.8249, 8.32651, -0.246416][::-1])(x)]) # J14 eq 2
    ax.plot(x, y_up, c='k', ls='dashed', lw=1, label='Juneau+2014')
    #ax.plot(x, y_lo, c='brown', ls='dashed', lw=2)
    
    x_shift = -0.75
    y_up_shifted = np.piecewise(x, [x + x_shift <= 10, x + x_shift > 10], [lambda x: (0.375 / (x + x_shift - 10.5)) + 1.14, lambda x: np.poly1d([410.24, -109.333, 9.71731, -0.288244][::-1])(x + x_shift)]) # J14 eq 1
    ax.plot(x, y_up_shifted, c='k', ls='solid', lw=1, label='Juneau+2014\n+ 0.75 dex (Coil+2015)')
    ax.legend(loc='best', fontsize=args.fontsize / args.fontfactor)

    plt.show(block=False)

    return fig

# --------------------------------------------------------------------------------------------------------------------
def get_adaptive_bins_nmax(df_subset, m_range, s_range, max_n=20):
    '''
    m_range: (min, max) of log_mass for this specific tile
    s_range: (min, max) of log_sfr for this specific tile
    Courtesy of this function: Gemini
    '''
    # Count how many galaxies are in this specific rectangular area
    mask = (df_subset['log_mass'] >= m_range[0]) & (df_subset['log_mass'] < m_range[1]) & \
           (df_subset['log_sfr'] >= s_range[0]) & (df_subset['log_sfr'] < s_range[1])
    
    subset = df_subset[mask]
    n_count = len(subset)

    # Base case: if count is small OR area is already very tiny, stop splitting
    if n_count <= max_n or (m_range[1] - m_range[0]) < 0.1:
        if n_count == 0: return []
        # Return the coordinates and the mean value for this leaf node
        return [{'m_min': m_range[0], 'm_max': m_range[1], 's_min': s_range[0], 's_max': s_range[1], 'n_count': n_count}]
    
    # Recursive step: Split into 4 quadrants
    m_mid = (m_range[0] + m_range[1]) / 2
    s_mid = (s_range[0] + s_range[1]) / 2
    
    results = []
    results.extend(get_adaptive_bins_nmax(subset, (m_range[0], m_mid), (s_range[0], s_mid))) # Bottom-Left
    results.extend(get_adaptive_bins_nmax(subset, (m_mid, m_range[1]), (s_range[0], s_mid))) # Bottom-Right
    results.extend(get_adaptive_bins_nmax(subset, (m_range[0], m_mid), (s_mid, s_range[1]))) # Top-Left
    results.extend(get_adaptive_bins_nmax(subset, (m_mid, m_range[1]), (s_mid, s_range[1]))) # Top-Right
    
    return results

# --------------------------------------------------------------------------------------------------------------------
def get_adaptive_bins_nmin(df, m_range, s_range, min_n=20):
    '''
    Recursively bins the Mass-SFR plane ensuring each bin has at least min_n galaxies.
    Courtesy of this function: Gemini
    '''    
    m_min, m_max = m_range
    s_min, s_max = s_range
    
    # Filter galaxies within this current rectangle
    mask = (df['log_mass'] >= m_min) & (df['log_mass'] < m_max) & (df['log_sfr'] >= s_min) & (df['log_sfr'] < s_max)
    subset = df[mask]
    count = len(subset)
    
    # If we are already below min_n, this is a terminal bin
    if count < min_n:
        return []

    # Calculate midpoints for a potential 2x2 split
    m_mid = (m_min + m_max) / 2
    s_mid = (s_min + s_max) / 2
    
    # Define the 4 potential quadrants
    quads = [((m_min, m_mid), (s_min, s_mid)), ((m_mid, m_max), (s_min, s_mid)), ((m_min, m_mid), (s_mid, s_max)), ((m_mid, m_max), (s_mid, s_max))]
    
    # Check if EVERY quadrant in the potential split would have >= min_n
    can_split = True
    for (mq, sq) in quads:
        q_count = df[(df['log_mass'] >= mq[0]) & (df['log_mass'] < mq[1]) & (df['log_sfr'] >= sq[0]) & (df['log_sfr'] < sq[1])].shape[0]
        if q_count < min_n:
            can_split = False
            break
            
    # If we can split, recurse into children
    if can_split:
        bins = []
        for (mq, sq) in quads:
            bins.extend(get_adaptive_bins_nmin(df, mq, sq, min_n))
        return bins
    else:
        # Cannot split further without violating min_n, return current bin
        return [{'m_min': m_min, 'm_max': m_max, 's_min': s_min, 's_max': s_max, 'n_galaxies': count, 'galaxy_ids': subset['id'].tolist()}]
    
# --------------------------------------------------------------------------------------------------------------------
def bin_SFMS_adaptive(df, method_text = '_adaptive', max_n=None, min_n=None):
    '''
    Bins in SFMS plane in an adaptive but regular-binned way
    Returns dataframe with additional columns containing '_linear', and list of unique bins
    '''
    if max_n is not None: final_bins = get_adaptive_bins_nmax(df, (log_mass_bins[0],log_mass_bins[-1]), (log_sfr_bins[0],log_sfr_bins[-1]), max_n=max_n)
    elif min_n is not None: final_bins = get_adaptive_bins_nmin(df, (log_mass_bins[0],log_mass_bins[-1]), (log_sfr_bins[0],log_sfr_bins[-1]), min_n=min_n)

    df[f'bin_id{method_text}'] = -1
    df[f'mass_interval{method_text}'] = None
    df[f'sfr_interval{method_text}'] = None
    
    for i, b in enumerate(final_bins):
        mask = (df['log_mass'] >= b['m_min']) & (df['log_mass'] < b['m_max']) & (df['log_sfr'] >= b['s_min']) & (df['log_sfr'] < b['s_max'])
        df.loc[mask, f'bin_id{method_text}'] = i
        
        df.loc[mask, f'mass_interval{method_text}'] = pd.Interval(left=b['m_min'], right=b['m_max'], closed='right')
        df.loc[mask, f'sfr_interval{method_text}'] = pd.Interval(left=b['s_min'], right=b['s_max'], closed='right')
        df[f'bin_intervals{method_text}'] = list(zip(df[f'mass_interval{method_text}'], df[f'sfr_interval{method_text}']))

    df = df[df[f'bin_id{method_text}'] != -1].copy()
    bin_list = list(pd.unique(df[f'bin_intervals{method_text}']))

    return df, bin_list

# --------------------------------------------------------------------------------------------------------------------
def bin_SFMS_linear(df, method_text = '_linear'):
    '''
    Bins in SFMS plane in a linear, regular-binned way
    Returns dataframe with additional columns containing '_linear', and list of unique bins
    '''
    df[f'mass_interval{method_text}'] = pd.cut(df['log_mass'], bins=log_mass_bins)
    df[f'sfr_interval{method_text}'] = pd.cut(df['log_sfr'], bins=log_sfr_bins)
    df = df.dropna(subset=[f'mass_interval{method_text}', f'sfr_interval{method_text}'])
    df[f'bin_intervals{method_text}'] = list(zip(df[f'mass_interval{method_text}'], df[f'sfr_interval{method_text}']))

    all_mass_intervals = df[f'mass_interval{method_text}'].cat.categories
    all_sfr_intervals = df[f'sfr_interval{method_text}'].cat.categories
    bin_list = list(itertools.product(all_mass_intervals, all_sfr_intervals))

    return df, bin_list

# --------------------------------------------------------------------------------------------------------------------
def bin_SFMS_voronoi(df, method_text='_voronoi', target_n=20):
    '''
    Bins the Mass-SFR plane ensuring each bin has approximately target_n galaxies.
    Courtesy of this function: Gemini
    '''    
    n_bins = len(df) // target_n
    coords = df[['log_mass', 'log_sfr']].values
    coords_mean = coords.mean(axis=0)
    coords_std = coords.std(axis=0)
    coords_scaled = (coords - coords_mean) / coords_std # we should normalize so one doesn't dominate the distance calculation

    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['VECLIB_MAXIMUM_THREADS'] = '1'
    os.environ['NUMEXPR_NUM_THREADS'] = '1'
    #kmeans = KMeans(n_clusters=n_bins, n_init=10, random_state=42) # This finds centers that partition the space into target_n chunks
    kmeans = KMeans(n_clusters=n_bins, n_init='auto', random_state=42)
    df[f'bin_id{method_text}'] = kmeans.fit_predict(coords_scaled)
    
    bin_summary = df.groupby(f'bin_id{method_text}').agg(n_galaxies=('id', 'count'), m_center=('log_mass', 'mean'), s_center=('log_sfr', 'mean'), galaxy_ids=('id', list)).reset_index()
    
    return df, bin_summary, kmeans.cluster_centers_, (coords_mean, coords_std)

# --------------------------------------------------------------------------------------------------------------------
def get_sfms_func(log_mass_arr, method, df=None):
    '''
    Compute the log_sfr_arr based on an input log_mass_arr and SFMS method
    Interpolates between the input log_mass_arr and the derived log_sfr_arr
    Returns the interpolated function
    '''
    if method == 'PASSAGE':
        #log_mass, log_SFR = get_SFMS_PASSAGE(log_mass_min, log_mass_max)
        coeff = np.polyfit(df['log_mass'], df['log_sfr'], deg=2) # fitting a quadratic polynomial to the data itself
        print(f'SFMS coefficients based on current PASSAGE data ({len(df)} galaxies): {coeff}')
        sfms_func = np.poly1d(coeff)
    else:
        log_mass_min, log_mass_max = np.min(log_mass_arr), np.max(log_mass_arr)
        redshift = 1.8 # based on the median PASSAGE redshift from Huvery+26

        if method == 'Whitaker14': (log_mass1, log_SFR1), (log_mass2, log_SFR2), (z1, z2) = get_SFMS_Whitaker14(log_mass_min, log_mass_max, redshift)
        elif method == 'Shivaei15': (log_mass1, log_SFR1), (log_mass2, log_SFR2), scatter = get_SFMS_Shivaei15(log_mass_min, log_mass_max)
        elif method == 'Popesso23': (log_mass1, log_SFR1), (log_mass2, log_SFR2) = get_SFMS_Popesso23(log_mass_min, log_mass_max, redshift)
        else: raise ValueError(f'Method {method} not found in the list of available SFMS literature methods: Whitaker14, Shivaei15, Popesso23')

        log_mass_arr = np.hstack([log_mass1, log_mass2])
        log_sfr_arr = np.hstack([log_SFR1, log_SFR2])
        if type(log_sfr_arr[0]) != np.float64: log_sfr_arr = unp.nominal_values(log_sfr_arr) # if it is an uncertainties array then just take the nominal values

        sfms_func = interp1d(log_mass_arr, log_sfr_arr, kind='linear', fill_value='extrapolate')

    return sfms_func

# --------------------------------------------------------------------------------------------------------------------
def bin_SFMS_distance(df, method_text = '_distance', delta_bin=0.2, n_adaptive_bins=None):
    '''
    Bins in SFMS plane based on the distance from a given SFMS relation in bins of width delta_bin
    Returns dataframe with additional columns containing '_distance', and list of bin edges
    '''
    if n_adaptive_bins is None: # make uniform width bins of width delta_bin
        max_dist = np.ceil(df['delta_sfms'].abs().max() / delta_bin) * delta_bin
        bin_edges = np.arange(-max_dist, max_dist + delta_bin, delta_bin)
        df[f'bin_intervals{method_text}'] = pd.cut(df['delta_sfms'], bins=bin_edges)
    else: # make n_adaptive_bins of non-uniform width
        df[f'bin_intervals{method_text}'], bin_edges = pd.qcut(df['delta_sfms'], q=n_adaptive_bins, retbins=True)

    bin_list = pd.unique(df[f'bin_intervals{method_text}'])

    return df, bin_list

# --------------------------------------------------------------------------------------------------------------------
def bin_SFMS_distance_mass(df, method_text = '_distance_mass', delta_bin=0.2, n_adaptive_bins=None, n_mass_bins=4):
    '''
    Bins in SFMS plane based on the distance from a given SFMS relation in bins of width delta_bin
    Returns dataframe with additional columns containing '_distance', and list of bin edges
    '''
    if n_adaptive_bins is None: # make uniform width bins of width delta_bin
        max_dist = np.ceil(df['delta_sfms'].abs().max() / delta_bin) * delta_bin
        bin_edges = np.arange(-max_dist, max_dist + delta_bin, delta_bin)
        df[f'bin_intervals{method_text}'] = pd.cut(df['delta_sfms'], bins=bin_edges)
        df[f'mass_intervals{method_text}'] = pd.cut(df['log_mass'], bins=n_mass_bins) # make n_mass_bins of equal widths
    else: # make n_adaptive_bins of non-uniform width
        #df[f'bin_intervals{method_text}'], bin_edges = pd.qcut(df['delta_sfms'], q=n_adaptive_bins, retbins=True)
        #df[f'mass_intervals{method_text}'] = df.groupby(f'bin_intervals{method_text}')['log_mass'].apply(lambda x: pd.qcut(x, q=n_mass_bins)).reset_index(level=0, drop=True) # make n_mass_bins of widths decided to have roughly equal galaxies in each bin

        df[f'bin_intervals{method_text}'], sfms_bin_edges = pd.qcut(df['delta_sfms'], q=n_adaptive_bins, retbins=True)
        df[f'mass_intervals{method_text}'], mass_bin_edges = pd.qcut(df['log_mass'], q=n_mass_bins, retbins=True)

    unique_bins_df = df[[f'bin_intervals{method_text}', f'mass_intervals{method_text}']].drop_duplicates().sort_values([f'bin_intervals{method_text}', f'mass_intervals{method_text}'])
    bin_list = list(unique_bins_df.to_records(index=False))

    return df, bin_list

# --------------------------------------------------------------------------------------------------------------------
def bin_SFMS_sfh(df, method_text = '_sfh', delta_sfh=0.2, n_sfh_bins=None, bin_by_col='delta_tform_ratio'):
    '''
    Bins in SFMS plane in an adaptive (or, optionally, regular) way based on a SFH parameter
    Returns dataframe with additional columns containing method_text, and list of unique bins
    '''

    if n_sfh_bins is not None:
        df[f'bin_intervals{method_text}'] = pd.qcut(df[bin_by_col], q=n_sfh_bins)
    else:
        custom_edges = np.arange(np.round(df[bin_by_col].min(), 2), np.round(df[bin_by_col].max(), 2) + delta_sfh, delta_sfh)
        df[f'bin_intervals{method_text}'] = pd.cut(df[bin_by_col], bins=custom_edges)

    bin_list = list(pd.unique(df[f'bin_intervals{method_text}']))

    return df, bin_list

# --------------------------------------------------------------------------------------------------------------------
def bin_SFMS_sfh_mass(df, method_text = '_sfh', delta_sfh=0.2, n_sfh_bins=None, n_mass_bins=4, bin_by_col='delta_tform_ratio'):
    '''
    Bins in SFMS plane in an adaptive (or, optionally, regular) way based on a SFH parameter
    Returns dataframe with additional columns containing method_text, and list of unique bins
    '''

    if n_sfh_bins is None: # make uniform width bins of width delta_sfh
        bin_edges = np.arange(np.round(df[bin_by_col].min(), 2), np.round(df[bin_by_col].max(), 2) + delta_sfh, delta_sfh)
        df[f'bin_intervals{method_text}'] = pd.cut(df[bin_by_col], bins=bin_edges)
        df[f'mass_intervals{method_text}'] = pd.cut(df['log_mass'], bins=n_mass_bins) # make n_mass_bins of equal widths
    else:
        df[f'bin_intervals{method_text}'], bin_edges = pd.qcut(df[bin_by_col], q=n_sfh_bins, retbins=True)
        df[f'mass_intervals{method_text}'] = df.groupby(f'bin_intervals{method_text}')['log_mass'].apply(lambda x: pd.qcut(x, q=n_mass_bins)).reset_index(level=0, drop=True) # make n_mass_bins of widths decided to have roughly equal galaxies in each bin

    
    unique_bins_df = df[[f'bin_intervals{method_text}', f'mass_intervals{method_text}']].drop_duplicates().sort_values([f'bin_intervals{method_text}', f'mass_intervals{method_text}'])
    bin_list = list(unique_bins_df.to_records(index=False))

    return df, bin_list

# --------------------------------------------------------------------------------------------------------------------
def get_field_waverange(args):
    '''
    Determines the min and max observed wavelength range for each PASSAGE field
    Saves on to a csv file
    Returns dataframe
    '''
    output_filename = args.input_dir / 'field_wave_ranges.csv'

    if not os.path.exists(output_filename):
        print(f'Creating new field wave range file..')

        # read in PASSAGE obs spreadsheet
        df = read_passage_spreadsheet(args=args)
        df = df[~(df['Mode'].str.contains('DIRECT'))][['Par#', 'Filter', 'Mode']]
        df = df.drop_duplicates(['Par#', 'Filter', 'Mode'])
        df = df.groupby(['Par#', 'Filter']).agg('count').reset_index()
        df = df.pivot_table(index=['Par#', 'Mode'], values=['Filter'], aggfunc=lambda x: ','.join(x)).reset_index()
        df = df.rename(columns={'Par#': 'field', 'Mode': 'nPA', 'Filter': 'filters'})

        reference_rows = []

        for _, row in df.iterrows():
            filters = [f.strip() for f in row['filters'].split(',')]
            
            mins = [filter_waverange_dict[f][0] for f in filters if f in filter_waverange_dict]
            maxes = [filter_waverange_dict[f][1] for f in filters if f in filter_waverange_dict]
            
            if mins and maxes:
                reference_rows.append({
                    'field': row['field'],
                    'nPA': row['nPA'],
                    'filters': row['filters'],
                    'obs_min': min(mins),
                    'obs_max': max(maxes)
                })

        df = pd.DataFrame(reference_rows)
        df.to_csv(output_filename, index=False)
        print(f'Written field wave range file as {output_filename}')
    else:
        print(f'Reading from existing waverange file: {output_filename}')
    
    df = pd.read_csv(output_filename)

    return df

# ----------------------------------------------------------------------------------------------------------------
def compute_phi50_from_sed(df, n_bins=7, dsfr_prefix='contvz:dsfr', tform50_in_gyr=True):
    '''
    Computes per-galaxy physical SFR at t50 and delta_log_sfr / delta_log_mass with 
    uncertainty propagation.

    Returns
    -------
    pandas.DataFrame
        Updated DataFrame with 4 additional columns:
        - `sfr_t50_50`: Median SFR at t50 [M_sun/yr]
        - `sfr_t50_err`: 1-sigma uncertainty on SFR at t50
        - `delta_log_sfr_delta_log_mass_50`: Median (log SFR_curr - log SFR_t50) / log(2)
        - `delta_log_sfr_delta_log_mass_err`: 1-sigma uncertainty on the ratio
    '''
    df_out = df.copy()
    log_sfr_t50_val, log_sfr_t50_err = [], []
    dlog_ratio_val, dlog_ratio_err = [], []

    for idx, row in df_out.iterrows():
        bin_edges = np.array([row[f"bin_edge_{b}"] for b in range(n_bins + 1)], dtype=float)  # in Myr           
        bin_widths = np.diff(bin_edges * 1e6)          # in years

        # Parse dsfr/dsfh values as ufloats with 1-sigma symmetric error
        dsfr_ufloats = []
        for k in range(1, n_bins):
            val_50 = row[f"{dsfr_prefix}{k}_50"]
            val_err = (row[f"{dsfr_prefix}{k}_84"] - row[f"{dsfr_prefix}{k}_16"]) / 2.0
            dsfr_ufloats.append(ufloat(val_50, val_err))

        # Parse formed mass as ufloat
        log_mass_current = ufloat(row[f"log_mass"], row[f"log_mass_u"])
        log_mass_formed = ufloat(row[f"formed_mass_50"], (row[f"formed_mass_84"] - row[f"formed_mass_16"]) / 2.0)
        linear_mass_formed = 10**log_mass_formed

        # Reconstruct physical SFRs for each bin as correlated ufloats
        cum_dsfr = [ufloat(0, 0)]
        running_sum = ufloat(0, 0)
        for d in dsfr_ufloats:
            running_sum = running_sum + d
            cum_dsfr.append(running_sum)

        rel_sfrs = [10**(-cd) for cd in cum_dsfr]
        rel_formed_mass = sum(r * w for r, w in zip(rel_sfrs, bin_widths))
        
        # SFR of youngest bin (bin 0: 0-30 Myr)
        sfr_0 = linear_mass_formed / rel_formed_mass
        sfr_bins = [sfr_0 * r for r in rel_sfrs]

        # Identify bin containing tform50
        t50_nom = row['tform50_50']
        t50_myr = t50_nom * 1000.0 if tform50_in_gyr else t50_nom
        
        bin_idx = np.searchsorted(bin_edges, t50_myr, side='right') - 1
        bin_idx = int(np.clip(bin_idx, 0, n_bins - 1))

        log_sfr_t50 = unp.log10(sfr_bins[bin_idx])
        log_sfr_curr = unp.log10(sfr_0)  # Current SFR (youngest bin)
        #log_sfr_curr = unp.ufloat(row['log_sfr'], row['log_sfr_u'])

        # Compute Delta log SFR / Delta log Mass
        dlog_ratio = (log_sfr_curr - log_sfr_t50) / (log_mass_current - unp.log10(linear_mass_formed / 2))

        # Store nominal values and propagated uncertainties
        log_sfr_t50_val.append(unp.nominal_values(log_sfr_t50))
        log_sfr_t50_err.append(unp.std_devs(log_sfr_t50))
        
        dlog_ratio_val.append(unp.nominal_values(dlog_ratio))
        dlog_ratio_err.append(unp.std_devs(dlog_ratio))

    # Add columns to DataFrame
    df_out['log_sfr_t50'] = log_sfr_t50_val
    df_out['log_sfr_t50_u'] = log_sfr_t50_err
    df_out['ratio_delta_sfr_mass'] = dlog_ratio_val
    df_out['ratio_delta_sfr_mass_u'] = dlog_ratio_err

    phi50 = unp.degrees(unp.tan(unp.uarray(dlog_ratio_val, dlog_ratio_err)))
    df_out['phi50'] = np.clip(unp.nominal_values(phi50), -90.0, 90.0)
    df_out['phi50_u'] = unp.std_devs(phi50)

    return df_out

# --------------------------------------------------------------------------------------------------------------------
def read_passage_sed_catalog(filename, include_cosmos2020=False):
    '''
    Read the combined master catalog from PASSAGE SED fits, rename a few columns, and only keep the mass and SFR columns
    Return pandas dataframe
    '''
    if Path(filename).suffix == '.fits':
        print(f'Reading master PASSAGE SED catalog from {filename}..')
        full_df = Table.read(filename).to_pandas()
        full_df['field'] = full_df['field'].astype(str)
    else:
        print(f'Reading PASSAGE line finding catalog from {filename}..')
        full_df = pd.read_csv(filename, header=0, sep='\t')
        full_df = full_df[full_df['mass_50'] > 0].reset_index(drop=True) # to get only those sources that have stellar mass measured
        full_df = full_df.drop('id', axis=1)

    # -------merging with COSMOS2020 catalog--------------------
    filename2 = Path(str(filename).replace('web', '2020'))
    if os.path.exists(filename2) and include_cosmos2020:
        if Path(filename2).suffix == '.fits':
            print(f'Also reading master PASSAGE SED catalog from {filename2}..')
            full_df2 = Table.read(filename2).to_pandas()
        else:
            print(f'Also reading PASSAGE line finding catalog from {filename2}..')
            full_df2 = pd.read_csv(filename2, header=0, sep='\t')
            full_df2 = full_df2[full_df2['mass_50'] > 0].reset_index(drop=True) # to get only those sources that have stellar mass measured
            full_df2 = full_df.drop('id', axis=1)

        index_cols = ['field', 'id_photcat']
        target_cols = ['stellar_mass_50', 'stellar_mass_16', 'stellar_mass_84',
                          'sfr_50', 'sfr_16', 'sfr_84',
                          'ssfr_50', 'ssfr_16', 'ssfr_84'] # check if these columns are empty (nan) in the cosmosweb df, and if so, then draw their values from the cosmos2020 df
        df1_idx = full_df.set_index(index_cols)
        df2_idx = full_df2.drop_duplicates(subset=index_cols).set_index(index_cols)

        for thiscol in target_cols:
            full_df[thiscol] = df1_idx[thiscol].fillna(df2_idx[thiscol]).values

    # ------renaming columns---------
    if 'cosmoswebid_1' in full_df: full_df.drop('cosmoswebid_1', axis=1, inplace=True)
    full_df.rename(columns={'Par':'field', 'passage_id':'id', 'id_photcat':'id', 'objid':'id', 'field_id':'id', 'z_best':'redshift', 
                            'zbest':'redshift', 'mass_50':'log_mass', 'stellar_mass_50':'log_mass', 'ssfr_50':'log_ssfr', 'sfr_50':'sfr', 
                            'ra_obj':'ra', 'dec_obj':'dec', 'cosmoswebid_2': 'cosmoswebid'}, inplace=True)

    # -----------computing new columns------------
    if 'stellar_mass_84' in full_df: full_df['log_mass_u'] = (full_df['stellar_mass_84'] - full_df['stellar_mass_16']) / 2 # mass is already in log scale in the catalog
    else: full_df['log_mass_u'] = (full_df['mass_84'] - full_df['mass_16']) / 2
    full_df['log_ssfr_u'] = (full_df['ssfr_84'] - full_df['ssfr_16']) / 2 # ssfr is already in log scale in the catalog

    sfr_quant = unp.uarray(full_df['sfr'], (full_df['sfr_84'] - full_df['sfr_16']) / 2)
    log_sfr_quant = unp.log10(sfr_quant)
    full_df['log_sfr'] = unp.nominal_values(log_sfr_quant)
    full_df['log_sfr_u'] = unp.std_devs(log_sfr_quant)
    
    full_df['delta_tform_50_10'] = full_df['tform50_50'] - full_df['tform10_50']
    full_df['delta_tform_90_50'] = full_df['tform90_50'] - full_df['tform50_50']
    full_df['delta_tform_90_10'] = full_df['tform90_50'] - full_df['tform10_50']
    full_df['delta_tform_ratio'] = full_df['delta_tform_90_50'] / full_df['delta_tform_50_10']

    full_df = compute_phi50_from_sed(full_df)

    # --------extracting relevant columns-----------
    if 'cosmoswebid' not in full_df:
        full_df['cosmoswebid'] = np.nan
    columns_to_extract = ['field', 'id', 'cosmoswebid', 'redshift', 
                          'log_mass', 'log_mass_u', 'log_sfr', 'log_sfr_u', 'log_ssfr', 'log_ssfr_u', 
                          'delta_tform_50_10', 'delta_tform_90_50', 'delta_tform_90_10', 'delta_tform_ratio',
                          'log_sfr_t50', 'log_sfr_t50_u', 'ratio_delta_sfr_mass', 'ratio_delta_sfr_mass_u', 
                          'phi50', 'phi50_u']
    df = full_df[columns_to_extract]
    df['field'] = df['field'].astype(str)
    nobj1 = len(df)

    df = df.dropna(subset=['log_mass', 'log_sfr'])
    nobj2 = len(df)
    print(f'\n\tOut of initial {nobj1} objects, {nobj2} objects from {len(pd.unique(df["field"]))} fields ({pd.unique(df["field"])}) had mass available.')

    return df

# --------------------------------------------------------------------------------------------------------------------
def get_suffixes_and_paths(args, required_lines=[]):
    '''
    Determine the paths and suffixes based on the user input options and adds them to args attributes
    Returns args
    '''
    # ------------add new keywords to args---------------
    args.line_list = required_lines.copy()
    if 'Ha' in required_lines and 'SII' not in args.line_list: args.line_list += ['SII'] # if Halpha is required so usually SII must also be present, so might as well use it for stacking where available
    #if 'OII' in required_lines and 'NeIII-3867' not in args.line_list: args.line_list += ['NeIII-3867'] # if OII is required so usually NeIII must also be present, so might as well use it for stacking where available
    print(f'\nWill stack and compute metallicity using these {len(args.line_list)} lines: {args.line_list}.\n')

    args.deproject_text = '_nodeproject' if args.skip_deproject else ''
    args.rescale_text = '_norescale' if args.skip_re_scaling else ''
    if 'NB' in args.Zdiag: args.C25_text = '_resetBD' if args.reset_bd else '_Zprior' if args.nb_prior else '_Z_massprior' if args.nb_mass_prior else '_Z_centralprior' if args.nb_central_prior else ''
    else: args.C25_text = '_wC25' if args.use_C25 else ''
    args.fold_text = '_folded' if args.fold_maps else ''
    args.binned_text = f'_binned_{args.target_line}_{args.target_snr}' if args.bin_spatial else ''
    args.scaling_line_text = f'_scaleby_{args.scaling_line}'
    args.zcut_text = f'_zcut_{args.zcut}' if args.zcut is not None else ''
    args.cut_z_flag_text = f'_zflag_cut_{args.cut_z_flag}{args.zcut_text}' if args.cut_z_flag is not None else f'{args.zcut_text}'
    args.npa_text = f'_{args.npa:d}PA' if args.npa is not None else ''
    args.inc_cut_text = f'_inccut_{args.inc_cut}' if args.inc_cut is not None else ''
    args.par682_text = '_wPar682' if args.include_par682 else ''
    args.hst_text = '_wHST' if args.include_hst else ''
    args.cut_z_flag_text = args.cut_z_flag_text + args.npa_text + args.inc_cut_text + args.par682_text + args.hst_text
    
    if len(required_lines) > 0:
        args.required_lines_text = '_lines_' + ','.join(args.line_list)
        if args.sn_cut_all is not None:
            args.snr_cut_text = f'_sn_all_{args.sn_cut_all}'
        else:
            args.snr_cut_text = ''
            if args.sn_cut_o3 is not None:
                args.snr_cut_text += f'_sn_O3_{args.sn_cut_o3}'
            if args.sn_cut_ha is not None:
                args.snr_cut_text += f'_sn_Ha_{args.sn_cut_ha}'
            if args.sn_cut_hb is not None:
                args.snr_cut_text += f'_sn_Hb_{args.sn_cut_hb}'
    else:
        args.required_lines_text = ''
        args.snr_cut_text = ''

    # ------------------determine fil and path names---------
    if args.do_all_fields:
        root_dir = args.output_dir
    # ---------curtailing to single-field----------------
    else:
        root_dir = args.output_dir / args.field
    args.stacking_dir = root_dir / f'stacking{args.required_lines_text}{args.snr_cut_text}{args.cut_z_flag_text}'

    return args

# --------------------------------------------------------------------------------------------------------------------
def get_stacking_sample(passage_catalog_filename, args, required_lines=[], sfms='Popesso23'):
    '''
    Read the combined master catalog from PASSAGE SED fits, rename a few columns, and only keep the mass and SFR columns
    Return pandas dataframe
    '''
    args = get_suffixes_and_paths(args, required_lines=required_lines)
    
    # -----------making new sample file-----------------------
    calculate_indiv_logOH = True
    args.NB_text = '_resetBD' if args.reset_bd else '_Zprior' if args.nb_prior else '_Z_massprior' if args.nb_mass_prior else '_Z_centralprior' if args.nb_central_prior else ''
    sample_filename = args.stacking_dir / f'sample{args.NB_text}.csv' if calculate_indiv_logOH else args.stacking_dir / f'sample.csv'
    if not os.path.exists(sample_filename) or args.clobber_sample:
        print(f'\nSample list does not exist at {sample_filename}, so making new one..')

        # ---------reading the parent SED file------------------
        df = read_passage_sed_catalog(passage_catalog_filename, include_cosmos2020=args.include_cosmos2020)
        
        if not args.do_all_fields:
            df = df[df['field'] == args.field]        

        # ----------discard based on redshift--------------------------
        if args.npa == 2:
            nobj0 = len(df)
            df = df[df['field'].isin(fields_with_2PA)]
            print(f'\tOut of the {nobj0} objects, {len(df)} had {args.npa:d} PAs from {len(pd.unique(df["field"]))} fields ({pd.unique(df["field"])})')

        # ----------discard based on redshift flag--------------------------
        if args.cut_z_flag is not None:
            nobj1 = len(df)
            huberty_catalog_filename = args.output_dir / 'catalogs' / 'passage_cosmos_redshift_catalog_v3_internal_with_EW.dat'
            print(f'Reading from {huberty_catalog_filename}, to impose z_flag cuts at < {args.cut_z_flag}..')
            df_speccat = pd.read_csv(huberty_catalog_filename)
            df_speccat = df_speccat.drop('id', axis=1)
            df_speccat = df_speccat.rename(columns={'field_id': 'id', 'z_best': 'redshift_huberty', 'emline_flag': 'z_flag'})
            df_speccat = df_speccat[['field', 'id', 'redshift_huberty', 'z_flag']]
            df_speccat['id'] = df_speccat['id'].astype(int)

            df = df.merge(df_speccat, on=['field', 'id'], how='inner')
            df = df[df['z_flag'] < args.cut_z_flag]
            print(f'\tOut of the {nobj1} objects, {len(df)} had z_flag < {args.cut_z_flag} from {len(pd.unique(df["field"]))} fields ({pd.unique(df["field"])})..')
        
        '''
        # ------------cut by presence of required lines------------------
        if len(required_lines) > 0:
            df = df.merge(df_field_waverange[['field', 'obs_min', 'obs_max']], on='field', how='left')

            target_rest_waves = [rest_wave_dict[line] / 1e3 for line in required_lines] # rest_wave_dict is in nm, converting it to microns
            min_rest_wave = min(target_rest_waves)
            max_rest_wave = max(target_rest_waves)

            min_obs_waves = min_rest_wave * (1 + df['redshift'])
            max_obs_waves = max_rest_wave * (1 + df['redshift'])

            df = df[(df['obs_min'] <= min_obs_waves) & (max_obs_waves <= df['obs_max'])]
            print(f'\tOut of which {len(df)} made the redshift cut for required lines {required_lines}')
        '''
        # --------including pre-redshift-verified Par682 objects from separate catalog, if needed---------------
        if args.include_par682 or args.include_hst:
            noncosmos_catalog_filename = passage_catalog_filename.parent / 'SED_fits_v1.3.2.fits'
            df_noncosmos = read_passage_sed_catalog(noncosmos_catalog_filename) # these objects are already in Par682 SED catalog, i.e., have 2 orients, and have reliable z
            nobj7 = len(df_noncosmos)

            # -------extracting required fields---------
            fields_to_extract = []
            if args.include_hst:
                fields_to_extract += ['Par016', 'Par019', 'Par021', 'Par034', 'Par040', 'Par042', 'Par044']
            if args.include_par682:
                fields_to_extract += ['Par682']
            if args.npa == 2:
                fields_to_extract = list(set(fields_to_extract) - set(['Par019']))
            
            df_noncosmos = df_noncosmos[df_noncosmos['field'].isin(fields_to_extract)]
            print(f'\tOut of the {nobj7} objects, {len(df_noncosmos)} had survived the cut for {len(fields_to_extract)} field/s..')

            if args.npa == 2:
                df_noncosmos = df_noncosmos[df_noncosmos['field'].isin(non_cosmos_fields_with_2PA)]
                print(f'\tOut of which, {len(df_noncosmos)} had survived the cut for 2PA field/s..')

            df = pd.concat([df, df_noncosmos], ignore_index=True)
            print(f'\tUpon including non-cosmos fields, we now have {len(df)} objects from {len(pd.unique(df["field"]))} fields ({pd.unique(df["field"])})..')

        # --------curtailing to desired SFR-mass limits--------------
        df = df[(df['log_sfr'].between(log_sfr_bins.min(), log_sfr_bins.max())) & (df['log_mass'].between(log_mass_bins.min(), log_mass_bins.max()))]
        print(f'\tOut of which {len(df)} made the extreme mass-sfr cut: log mass within ({log_mass_bins.min()}, {log_mass_bins.max()}) amd log sfr within ({log_sfr_bins.min()}, {log_sfr_bins.max()})')

        # ----------discard based on redshift--------------------------
        if args.zcut is not None:
            zcut = [float(item) for item in args.zcut.split(',')]
            nobj0 = len(df)
            df = df[df['redshift'].between(zcut[0], zcut[1])]
            print(f'\tOut of the {nobj0} objects, {len(df)} had {zcut[0]:.2f} < z < {zcut[1]:.2f} from {len(pd.unique(df["field"]))} fields ({pd.unique(df["field"])})')

        # ------------------determine file and path names---------
        if args.do_all_fields:
            re_catalog_filename = args.output_dir / f'catalogs/all_fields_re_list.fits'
        else:
            re_catalog_filename = args.output_dir / f'catalogs/{args.field}_re_list.fits'

        # ---------merge with effective radius catalog--------------------
        # ---------THIS IS WHERE THE COSMOS2020 FIELDS ARE AUTOMATICALLY DISCARDED AND ----------
        # ------- ONLY COSMOS-WEB FIELDS STAY, BECAUSE RE DATAFRAME DOES NOT HAVE THE C2020 FIELDS --------------- 
        if os.path.exists(re_catalog_filename):
            df_re = Table.read(re_catalog_filename).to_pandas()
            if 'redshift' in df_re: df_re.drop(columns=['redshift'], axis=1, inplace=True)
            df_re['id'] = df_re['id'].astype(int)
            df_re['field'] = df_re['field'].astype(str)
            df_re = df_re[df_re['re_kpc'] > 0]
            df = pd.merge(df, df_re, on=['field', 'id'], how='inner')
            print(f'\tOut of which {len(df)} objects from {len(pd.unique(df["field"]))} fields ({pd.unique(df["field"])}) are have Re computed..')
        else:
            raise FileNotFoundError(f're catalog not found at {re_catalog_filename}; please create this file first by running compute_re.py. Exiting.')

        # -------merge with all spec/photcats and to get emission line fluxes and morphology, by looping over fields--------------
        df['id'] = df['id'].astype(np.int64)
        print(f'\nCombining all speccats and photcats to one file each, before merging to df, might take a few seconds..')
        fields = pd.unique(df['field'])

        df_master_speccat = pd.DataFrame()
        lines_to_extract = list(set(required_lines) | set(['OIII', 'Hb']) | set(['SII']))
        linecols = np.hstack([[f'flux_{item}', f'err_{item}', f'sn_{item}'] for item in lines_to_extract])
        speccat_cols_to_extract_wlf = np.hstack([['field', 'id', 'redshift_linefinding'], linecols])
        speccat_cols_to_extract_wgr = np.hstack([['field', 'id', 'redshift_grizli'], linecols])
        speccat_cols_to_extract_wlfgr = np.hstack([['field', 'id', 'redshift_linefinding', 'redshift_grizli'], linecols])
        multi_dim_cols = ['cdf_z']

        df_master_photcat = pd.DataFrame()
        photcat_cols_to_extract = ['field', 'id', 'a_image', 'b_image', 'theta_image']
        
        for this_field in fields:
            '''
            # ------speccat from grizli: these fluxes will be used for MEx and flux scaling-----
            speccat_filename = args.input_dir / this_field / 'Products' / f'{this_field}_speccat.fits'
            print(f'\tReading speccat from grizli {speccat_filename.name}')
            tab_spec_this_field = GTable.read(speccat_filename)
            tab_spec_this_field.remove_columns(multi_dim_cols)
            df_spec_this_field = tab_spec_this_field.to_pandas()
            df_spec_this_field = df_spec_this_field.rename(columns={'redshift': 'redshift_grizli'})
            '''        
            # ------speccat from linefinding: these fluxes will be used for MEx and flux scaling-----
            linefinding_catalog = args.output_dir / 'catalogs' / f'{this_field}lines_catalog_master.dat' # first, will look for 'catalog_master'
            if not os.path.exists(linefinding_catalog): # if 'catalog_master' unavailable, will look for 'catalog_kalina'
                linefinding_catalog = Path(str(linefinding_catalog).replace('master', 'kalina'))
            if not os.path.exists(linefinding_catalog): # if 'catalog_kalina' unavailable, will look for 'catalog_farhan'
                linefinding_catalog = Path(str(linefinding_catalog).replace('kalina', 'farhan'))
            if not os.path.exists(linefinding_catalog): # if 'catalog_farhan' unavailable, skip this field
                print(f'\tDid not find {linefinding_catalog.name}, so skipping field {this_field}; and losing out on {len(df[df["field"] == this_field])} objects')
                df = df[~(df["field"] == this_field)]
                continue
            print(f'\tReading speccat from linefinding {linefinding_catalog.name}')
            df_spec_this_field = pd.read_table(linefinding_catalog, delim_whitespace=True, comment='#')
            df_spec_this_field = df_spec_this_field.rename(columns={'objid':'id'})
            
            line_labels_dict = {'OII':'o2_3727_3730', 'OIII':'o3_5007', 'Ha':'ha_6565', 'Hb':'hb_4863', 'SII':'s2_6716_6731', 'NeIII-3867':'ne3_3869'}
            for this_line in lines_to_extract: # modifying column names to match that from grizli speccat
                df_spec_this_field = df_spec_this_field.rename(columns = {f'{line_labels_dict[this_line]}_flux': f'flux_{this_line}', 
                                                                        f'{line_labels_dict[this_line]}_error': f'err_{this_line}'})
                df_spec_this_field[f'sn_{this_line}'] = df_spec_this_field[f'flux_{this_line}'] / df_spec_this_field[f'err_{this_line}']
                df_spec_this_field['id'] = df_spec_this_field['id'].astype(np.int64)
            df_spec_this_field = df_spec_this_field.rename(columns={'redshift': 'redshift_linefinding'})
            
            # ------speccat from grizli: these redshifts will be used for comparison and sample cut-----
            speccat_filename = args.input_dir / this_field / 'Products' / f'{this_field}_speccat.fits'
            print(f'\tReading speccat from grizli {speccat_filename.name}')
            tab_spec_this_field = GTable.read(speccat_filename)
            tab_spec_this_field.remove_columns(multi_dim_cols)
            df_grizli_this_field = tab_spec_this_field.to_pandas()
            df_grizli_this_field = df_grizli_this_field.rename(columns={'redshift': 'redshift_grizli'})[['id', 'redshift_grizli']]
            df_spec_this_field = pd.merge(df_spec_this_field, df_grizli_this_field, on=['id'], how='left')    
            
            # ------merging speccat-----
            df_spec_this_field['field'] = this_field
            try:
                df_master_speccat = pd.concat([df_master_speccat, df_spec_this_field[speccat_cols_to_extract_wlfgr]])
            except:
                try:
                    df_master_speccat = pd.concat([df_master_speccat, df_spec_this_field[speccat_cols_to_extract_wlf]])
                except:
                    df_master_speccat = pd.concat([df_master_speccat, df_spec_this_field[speccat_cols_to_extract_wgr]])

            # ------merging photcat-----
            photcat_filename = args.input_dir / this_field / 'Products' / f'{this_field}_photcat.fits'
            print(f'\tReading photcat from grizli {photcat_filename.name}')
            df_phot_this_field = GTable.read(photcat_filename).to_pandas()
            df_phot_this_field['field'] = this_field
            df_phot_this_field['id'] = df_phot_this_field['id'].astype(np.int64)
            df_master_photcat = pd.concat([df_master_photcat, df_phot_this_field[photcat_cols_to_extract]])

        df = pd.merge(df, df_master_speccat, on=['field', 'id'], how='left')    
        df = pd.merge(df, df_master_photcat, on=['field', 'id'], how='left')

        # -------removing redshifts that disagree between linefinding and grizli---------------
        nobj4 = len(df)
        df = df[np.abs(df['redshift_grizli'] - df['redshift_linefinding']) < 0.1]
        print(f'\tOut of the {nobj4} objects, {len(df)} had grizli and linefinding redshifts within 0.1 of each other..')

        # -------merge with COSMOS-Web photcat--------------
        cweb_photcat_name = args.root_dir / f'passage_data/{args.drv}/COSMOS/COSMOSWeb_mastercatalog_v1.1_only_objects_in_Huberty26.fits'
        print(f'Merging with COSMOS-Web photcat from {cweb_photcat_name}..')
        df_cw = Table.read(cweb_photcat_name).to_pandas()
        df_cw = df_cw.rename(columns={'id':'cosmoswebid'})
        cols_to_extract = ['a_image', 'b_image', 'theta_image']
        df = df.merge(df_cw[np.hstack((['cosmoswebid'], cols_to_extract))], on='cosmoswebid', suffixes=['_passage', '_cweb'], how='left')
        df['theta_image_cweb'] = np.radians(df['theta_image_cweb']) # originally PASSAGE PAs are in radians, but COSMOSWeb PAs are in degrees

        # -------cut based on reliability of PA (i.e. based on inc)-------
        if args.inc_cut is not None:
            nobj2 = len(df)
            df[f'inc_{survey_for_morphology}']=np.degrees(np.arccos(df[f'b_image_{survey_for_morphology}'] / df[f'a_image_{survey_for_morphology}']))
            df = df[df[f'inc_{survey_for_morphology}'] > args.inc_cut]
            print(f'\tOut of the {nobj2} objects, {len(df)} had inclination > {args.inc_cut}..')

        '''
        # ---------merge with Huberty catalog to get emission line fluxes--------------
        huberty_catalog_filename = args.output_dir / 'catalogs' / 'passage_cosmos_redshift_catalog_v3_internal_with_EW.dat'
        df_speccat = pd.read_csv(huberty_catalog_filename)
        df_speccat = df_speccat.drop('id', axis=1)
        df_speccat = df_speccat.rename(columns={'field_id': 'id', 'z_best': 'redshift_huberty', 'o3_4959_5007_flux': 'flux_OIII', 'hb_4863_flux': 'flux_Hb', 'snr_OIII': 'sn_OIII', 'snr_Hb': 'sn_Hb', 'ha_6565_flux': 'flux_Ha', 'snr_Ha': 'sn_Ha'})
        lines_to_extract = list(set(required_lines) | set(['OIII', 'Hb']))
        for line in lines_to_extract:
            df_speccat[f'err_{line}'] = df_speccat[f'flux_{line}'] / df_speccat[f'sn_{line}']
        linecols = np.hstack([[f'flux_{item}', f'err_{item}', f'sn_{item}'] for item in lines_to_extract])
        cols_to_extract = np.hstack([['field', 'id', 'redshift_huberty'], linecols])
        df_speccat = df_speccat[cols_to_extract]

        df = pd.merge(df, df_speccat, on=['field', 'id'], how='inner')
        '''
        
        # ------------cut by presence of required lines------------------
        if len(required_lines) > 0:
            nobj3 = len(df)
            target_cols = [f'flux_{line}' for line in required_lines]
            df = df[(df[target_cols] > 0).all(axis=1)]
            print(f'\tOut of the {nobj3} objects, {len(df)} objects from {len(pd.unique(df["field"]))} fields ({pd.unique(df["field"])}) made the redshift cut for required lines {required_lines}')
        
            # --------SNR cuts on some/all lines------------
            if args.sn_cut_all is not None:
                for line in required_lines:
                    df = df[(df[f'sn_{line}'] > args.sn_cut_all)]
                print(f'\tOut of which, {len(df)} objects make the SNR cut {args.sn_cut_all} for ALL {len(required_lines)} required lines..')
            else:
                if args.sn_cut_o3 is not None:
                    df = df[(df['sn_OIII'] > args.sn_cut_o3)]
                    print(f'\tOut of which, {len(df)} objects make the SNR cut {args.sn_cut_o3} for OIII..')
                if args.sn_cut_ha is not None:
                    df = df[(df['sn_Ha'] > args.sn_cut_ha)]
                    print(f'\tOut of which, {len(df)} objects make the SNR cut {args.sn_cut_ha} for Ha..')
                if args.sn_cut_hb is not None:
                    df = df[(df['sn_Hb'] > args.sn_cut_hb)]
                    print(f'\tOut of which, {len(df)} objects make the SNR cut {args.sn_cut_hb} for Hb..')

        # ----------------removing AGNs based on MEx---------------------
        nobj = len(df)
        df_temp = df.copy()

        snr_thresh = 3.0  # Detection threshold (e.g., 3-sigma)
        det_OIII = (df_temp['flux_OIII'] > 0) & (df_temp['err_OIII'] > 0) & (df_temp['sn_OIII'] >= snr_thresh)
        det_Hb = (df_temp['flux_Hb'] > 0) & (df_temp['err_Hb'] > 0) & (df_temp['sn_Hb'] >= snr_thresh)

        quant = unp.log10(unp.uarray(df_temp['flux_OIII'], df_temp['err_OIII']) / unp.uarray(df_temp['flux_Hb'], df_temp['err_Hb']))
        df_temp['O3Hb'] = unp.nominal_values(quant)
        df_temp['O3Hb_u'] = unp.std_devs(quant)
        
        log_m_shifted = (df_temp['log_mass'] - 0.75).values # shifting demarcation by 0.75 dex for high-z, Coil+15
        df_temp['O3Hb_J14_lim'] = np.piecewise(
            log_m_shifted,
            [log_m_shifted <= 10, log_m_shifted > 10],
            [lambda x: (0.375 / (x - 10.5)) + 1.14,
            lambda x: np.poly1d([410.24, -109.333, 9.71731, -0.288244][::-1])(x)
            ])
        
        is_agn = pd.Series(False, index=df.index)

        # -------Case 1: both lines detected: 1-sigma lower bound to mark AGNs-------------------------
        mask_both_det = det_OIII & det_Hb
        if mask_both_det.any():
            df_both = df_temp[mask_both_det]
            quant = unp.log10(unp.uarray(df_both['flux_OIII'], df_both['err_OIII']) / unp.uarray(df_both['flux_Hb'], df_both['err_Hb']))
            o3hb_val = unp.nominal_values(quant)
            o3hb_err = unp.std_devs(quant)
            is_agn.loc[mask_both_det] = (o3hb_val - o3hb_err) > df_both['O3Hb_J14_lim']
        else:
            df_both = None

        # -------Case 2: Hb not detected: 3-sigma lower limit on ratio used to mark AGNs-------------------------
        mask_hb_nondet = det_OIII & (~det_Hb) & (df_temp['err_Hb'] > 0)
        if mask_hb_nondet.any():
            df_hb_nondet = df_temp[mask_hb_nondet]
            hb_upper_limit_flux = snr_thresh * df_hb_nondet['err_Hb']
            o3hb_lower_limit = np.log10(df_hb_nondet['flux_OIII'] / hb_upper_limit_flux)
            df_hb_nondet['O3Hb'] = o3hb_lower_limit
            df_temp.loc[mask_hb_nondet, 'O3Hb'] = o3hb_lower_limit
            is_agn.loc[mask_hb_nondet] = o3hb_lower_limit > df_hb_nondet['O3Hb_J14_lim']
        else:
            df_hb_nondet = None

        # -------Case 3: OIII not detected: only for visualisation-------------------------
        mask_o3_nondet = det_Hb & (~det_OIII) & (df_temp['err_OIII'] > 0)
        if mask_o3_nondet.any():
            df_o3_nondet = df_temp[mask_o3_nondet]
            o3_upper_limit_flux = snr_thresh * df_o3_nondet['err_OIII']
            o3hb_upper_limit = np.log10(o3_upper_limit_flux / df_o3_nondet['flux_Hb'])
            df_o3_nondet['O3Hb'] = o3hb_upper_limit
            df_temp.loc[mask_o3_nondet, 'O3Hb'] = o3hb_upper_limit
        else:
            df_o3_nondet = None

        # Filter out identified AGNs from original DataFrame
        df_agn = df_temp[is_agn]
        df = df[~is_agn].reset_index(drop=True)

        print(f'\tOut of the {nobj} objects, {len(df_agn)} are above MEx line, so they are removed..')

        # --------------saving MEx----------------
        fig = plot_MEx(df_both, args, df_agn=df_agn, df_ulim=df_o3_nondet, df_llim=df_hb_nondet)
        save_fig(fig, args.stacking_dir, 'mass_excitation_colorby_redshift.png', args)
        if not args.plot_mex: plt.close(fig)

        # ----------------removing AGNs based on known AGN flags from COSMOS---------------------
        df_cosmos_agns = pd.DataFrame({'field': ['Par017', 'Par025', 'Par028', 'Par052'],
                                    'id': [334, 2898, 2038, 2518]}) # these are the objects that have agn_flag = 1 in Huberty+26 catalog (catalogs/passage_cosmos_redshift_catalog_v3_internal_with_EW.dat)
        idx_df = pd.MultiIndex.from_frame(df[['field', 'id']])
        idx_agns = pd.MultiIndex.from_frame(df_cosmos_agns[['field', 'id']])
        mask = idx_df.isin(idx_agns)
        df = df[~mask]
        print(f'\tOut of which, {mask.sum()} are removed based on known AGN flags from COSMOS, yielding a final sample is {len(df)} galaxies.')
        '''
        # ---------computing and adding individual galaxy integrated metallicities column-------
        if calculate_indiv_logOH:
            df = get_int_Z_NB(df, args)
        '''
        # --------writing sample to file--------------
        df.to_csv(sample_filename, index=None)
        print(f'Saved sample at {sample_filename}\n')
        
    # -----------reading existing sample file-----------------------
    else:
        print(f'Reading from existing sample list {sample_filename}\n')
        df = pd.read_csv(sample_filename)
    
    # -------------add delta sfms column--------------------
    nobj2 = len(df)
    args.sfms_func = get_sfms_func(df['log_mass'], sfms, df=df)

    df['log_sfr_ms_expected'] = args.sfms_func(df['log_mass'])
    df['delta_sfms'] = df['log_sfr'] - df['log_sfr_ms_expected']
    df = df.dropna(subset=['delta_sfms'])
    print(f'Out of the {nobj2} objects, {len(df)} had delta sfms computable')

    return df, args

# --------------------------------------------------------------------------------------------------------------------
def plot_inc_histogram(df, bin_col1, bin_col2, args):
    '''
    Plots the distribution of inclinations in each bin before stacking
    Saves the plot
    Returns nothing
    '''
    print(f'Making the inclination histogram..')
    df['inclination'] = np.degrees(np.arccos(df['b_image'] / df['a_image']))
    plot_df = df.dropna(subset=['inclination', bin_col1, bin_col2])

    grouped = plot_df.groupby([bin_col1, bin_col2])
    num_groups = len(grouped)
    n_cols = 2
    n_rows = int(np.ceil(num_groups / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(8, 7), sharex=True, sharey=True)
    axes_flat = axes.flatten() if num_groups > 2 else axes
    
    bins = np.linspace(plot_df['inclination'].min(), plot_df['inclination'].max(), 10)
    color = 'cornflowerblue'

    max_count = 0
    for _, group in grouped:
        counts, _ = np.histogram(group['inclination'], bins=bins)
        max_count = max(max_count, counts.max())
    global_y_max = max_count * 1.15

    for i, ((bin_interval, mass_interval), group) in enumerate(grouped):
        ax = axes_flat[i]
        ax.hist(
            group['inclination'], 
            bins=bins, 
            histtype='stepfilled',      # Outlines only, preventing muddy overlaps
            linewidth=1,          # Makes the steps easier to see
            alpha=0.8,            # Slight transparency just in case lines perfectly overlap
            color=color,
            edgecolor='k',
        )

        label_text = f"Bin: {bin_interval} | Mass: {mass_interval}"
        ax.text(
        0.05, 0.92, label_text, 
        transform=ax.transAxes, 
        fontsize=9,
        verticalalignment='top',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none')
        )
        ax.set_xlim(0, 90)
        ax.set_xticks([0, 15, 30, 45, 60, 75, 90])
        ax.set_yticks([max_count])
        ax.set_ylim(0, global_y_max)

    for j in range(num_groups, n_rows * n_cols):
        axes_flat[j].set_visible(False)

    fig.supxlabel('Inclination Angle (0° = Face-on, 90° = Edge-on)', fontsize=12, y=0.01)
    fig.supylabel('Count', fontsize=12, x=0.01)
    
    plt.subplots_adjust(wspace=0.0, hspace=0.0, left=0.07, right=0.97, bottom=0.07, top=0.95)
    save_fig(fig, args.fig_dir, f'inc_distributions.png', args)

# --------------------------------------------------------------------------------------------------------------------
def get_binned_df(args, df=None, method_text='', required_lines=[], sfms='Popesso23', plot_inc_hist=False):
    '''
    Read in the full SED dataframe and curtail and bin it as needed to produce the binned dataframe
    Returns binned pandas dataframe, bin_list, args (with added keywords)
    '''
    args = get_suffixes_and_paths(args, required_lines=required_lines)

    # ---------reading in the master SED catalog----------------
    if df is None:
        passage_catalog_filename = args.output_dir / 'catalogs' / passage_catalog
        df, args = get_stacking_sample(passage_catalog_filename, args, required_lines=required_lines, sfms=sfms)

    # --------------plotting inclination histogram--------------
    if plot_inc_hist:
        plot_inc_histogram(df, f'bin_intervals{method_text}', f'mass_intervals{method_text}', args)
    
    # -------------binning the mass-SFR plane-------------
    if args.adaptive_bins:
        if args.voronoi_bins:
            df, bin_summary, centers_scaled, scaling = bin_SFMS_voronoi(df, method_text=method_text, target_n=target_n)
            bin_list = [bin_summary, centers_scaled, scaling]
            args.binby_text = f'adap_binby_voronoi_ngal_{target_n}args.scaling_line_text'
        elif args.bin_by_sfh:
            df, bin_list = bin_SFMS_sfh(df, method_text=method_text, n_sfh_bins=n_sfh_bins, bin_by_col='delta_tform_ratio') # binning the dataframe in an adaptive way
            args.binby_text = f'adap_binby_sfh_{n_sfh_bins}'
        elif args.bin_by_sfh_mass:
            df, bin_list = bin_SFMS_sfh_mass(df, method_text=method_text, n_sfh_bins=n_sfh_bins, n_mass_bins=n_mass_bins, bin_by_col='delta_tform_ratio') # binning the dataframe in an adaptive way
            args.binby_text = f'adap_binby_sfh_{n_sfh_bins}_mass_{n_mass_bins}'
        elif args.bin_by_distance:
            df, bin_list = bin_SFMS_distance(df, method_text=method_text, n_adaptive_bins=n_adaptive_bins)
            args.binby_text = f'adap_binby_distance_{n_adaptive_bins}_sfms_{sfms}'
        elif args.bin_by_distance_mass:
            df, bin_list = bin_SFMS_distance_mass(df, method_text=method_text, n_adaptive_bins=n_adaptive_bins, n_mass_bins=n_mass_bins)
            args.binby_text = f'adap_binby_distance_{n_adaptive_bins}_sfms_{sfms}_mass_{n_mass_bins}'
        else:
            if args.min_gal_per_bin is not None:
                df, bin_list = bin_SFMS_adaptive(df, method_text=method_text, min_n=args.min_gal_per_bin) # binning the dataframe in an adaptive way
                args.binby_text = f'adap_binby_mass_sfr_mingal_{args.min_gal_per_bin}'
            else:
                df, bin_list = bin_SFMS_adaptive(df, method_text=method_text, max_n=args.max_gal_per_bin) # binning the dataframe in an adaptive way
                args.binby_text = f'adap_binby_mass_sfr_maxgal_{args.max_gal_per_bin}'
    else:
        if args.bin_by_sfh:
            df, bin_list = bin_SFMS_sfh(df, method_text=method_text, delta_sfh=delta_sfh) # binning the dataframe in an adaptive way
            args.binby_text = f'lin_binby_sfh_delta_sfh_{delta_sfh}'
        elif args.bin_by_distance:
            df, bin_list = bin_SFMS_distance(df, method_text=method_text, delta_bin=delta_sfms_bin)
            args.binby_text = f'lin_binby_distance_delta_bin_{delta_sfms_bin}_sfms_{sfms}'
        elif args.bin_by_distance_mass:
            df, bin_list = bin_SFMS_distance_mass(df, method_text=method_text, delta_bin=delta_sfms_bin, n_mass_bins=n_mass_bins)
            args.binby_text = f'lin_binby_distance_delta_bin_{delta_sfms_bin}_sfms_{sfms}_mass_{n_mass_bins}'
        else:
            df, bin_list = bin_SFMS_linear(df, method_text=method_text) # -binning the dataframe uniformly by mass and SFR bins
            args.binby_text = f'lin_binby_mass_sfr_delta_mass_{delta_log_mass}_delta_sfr_{delta_log_sfr}'

    args.binby_text += f'{args.scaling_line_text}'

    if not args.voronoi_bins:
        if args.bin_by_distance or args.bin_by_distance_mass or args.bin_by_sfh:
            bin_list = np.sort(bin_list)
        else:
            bin_list.sort(key=lambda x: (x[0].left, x[1].left))

    # ------determining field-specific paths, etc-----------
    output_dir = args.stacking_dir / f'{args.binby_text}'
    output_dir.mkdir(parents=True, exist_ok=True)
    
    args.fig_dir = output_dir / f'plots{args.deproject_text}{args.rescale_text}'
    Path(args.fig_dir / 'binmembers').mkdir(parents=True, exist_ok=True)
    
    args.fits_dir = output_dir / f'maps{args.deproject_text}{args.rescale_text}'
    args.fits_dir.mkdir(parents=True, exist_ok=True)

    args.grad_filename = args.fits_dir / f'stacked_{args.binby_text}{args.binned_text}{args.fold_text}_fits_allbins_Zdiag_{args.Zdiag}{args.C25_text}{args.deproject_text}{args.rescale_text}.fits'

    # --------------curtailiug bins for debugging-------------------
    #if args.debug_bin: bin_list = bin_list[1:2]
    if args.debug_bin: bin_list = bin_list[0:1]

    # ------determining field-specific paths, etc-----------
    if args.skip_re_scaling:
        args.pix_size = (2 * args.kpc_limit) / args.npix_side # kpc
    else:
        args.pix_size = (2 * args.re_limit) / args.npix_side # Re
    
    if args.fold_maps:
        offset = args.pix_size / 2 # half a pixel offset to make sure cells in 2D plot are aligned with centers and not edges
        if args.skip_re_scaling:
            args.extent = (-offset, args.kpc_limit - offset, -offset, args.kpc_limit - offset)
        else:
            args.extent = (-offset, args.re_limit - offset, -offset, args.re_limit - offset)
    else: 
        offset = args.pix_size / 2 # half a pixel offset to make sure cells in 2D plot are aligned with centers and not edges
        if args.skip_re_scaling:
            args.extent = (-args.kpc_limit - offset, args.kpc_limit - offset, -args.kpc_limit - offset, args.kpc_limit - offset)
        else:
            args.extent = (-args.re_limit - offset, args.re_limit - offset, -args.re_limit - offset, args.re_limit - offset)

    return df, bin_list, args

# --------------------------------------------------------------------------------------------------------------------
def get_int_Z_NB(df, args):
    '''
    Computes and returns the intregrated metallicity from a given dataframe, based on Bayesian
    statistics, using NebulaBayes
    '''
    from plot_stacked_maps import compute_Z_NB
    args.dered_in_NB = True
    print(f'Measuring NB metallicity from integrated line fluxes..')
    args.fits_dir = args.stacking_dir
    args.bin_text = f'individual_integrated{args.NB_text}'

    # -----dict for converting line label names to those acceptable to NB---------
    if args.use_original_NB_grid: line_label_dict = {'OII':'OII3726_29', 'Hb':'Hbeta', 'OIII':'OIII5007', 'OIII-4363':'OIII4363', 'OI-6302':'OI6300', \
                       'Ha':'Halpha', 'SII':'SII6716', 'NeIII-3867':'NeIII3869'}
    else: line_label_dict = {'OII':'OII3726_29', 'Hb':'Hbeta', 'OIII':'OIII5007', 'OIII-4363':'OIII4363', 'OI-6302':'OI6300', \
                       'Ha':'Halpha' if args.dered_in_NB else 'NII6583_Halpha', 'SII':'SII6716_31', 'NeIII-3867':'NeIII3869', 'OII-7325':'OII7320', \
                       'HeI-5877':'HeI5876', 'Hg':'Hgamma', 'Hd':'Hdelta', 'NII':'NII6583'}
    line_label_dict.update({k.upper(): v for k, v in line_label_dict.items()})
    df['logOH_int'] = np.nan
    df['logOH_int_u'] = np.nan

    for index, obj in df.iterrows():
        print(f'\n\tComputing metallicity for object {obj["field"]}:{obj["id"]} which is {index + 1} of {len(df)} objects..')
        line_int_array, line_label_array, line_waves_array = [], [], []
        
        for line in args.line_list:
            if line in line_label_dict.keys() and obj[f'flux_{line}'] > 0 and obj[f'err_{line}'] >= 0:
                line_int = unp.uarray(obj[f'flux_{line}'], obj[f'err_{line}'])
                line_int_array.append(line_int)
                line_label_array.append(line_label_dict[line])
                line_waves_array.append(rest_wave_dict[line] * 10) # factor of 10 to convert from nm to Angstroms

        # ----------calling NB----------------------
        args.this_stack_mass = obj['log_mass']
        logOH_int = compute_Z_NB(line_label_array, line_waves_array, line_int_array, args, ID_map=obj['id'])
        df.loc[index, 'logOH_indiv_int'] = logOH_int.n
        df.loc[index, 'logOH_indiv_int_u'] = logOH_int.s

    plt.close('all') # close all the hundreds of NB corner plots
    return df

# ----------declaring mass and SFR bins-------------------
delta_log_mass, delta_log_sfr = 0.5, 0.5
log_mass_bins = np.arange(6.5, 11.5 + delta_log_mass/2, delta_log_mass)
log_sfr_bins = np.arange(-2.5, 2.5 + delta_log_sfr/2, delta_log_sfr)

# ---------------choose which binning methods to try---------------
methods = [
            # 'adaptive_nmin', \
            # 'adaptive_nmax', \
            # 'adaptive_voronoi', \
            # 'adaptive_distance', \
            'adaptive_distance_mass', \
            # 'adaptive_sfh_mass', \
            # 'linear', \
            # 'linear_distance', \
            # 'linear_distance_mass', \
            # 'linear_sfh', \
            ]

target_n = 30 # for voronoi binning
#n_adaptive_bins = 4 # for distance (from SFMS) binning
n_adaptive_bins = 3 # for distance (from SFMS) binning
#n_mass_bins = 4 # number of mass bins within each distance (from SFMS) bin
n_mass_bins = 3 # number of mass bins within each distance (from SFMS) bin
delta_sfms_bin = 0.4 # delta in distance from SFMS in which to bin in the distance-from-SFMS method, unless binning adaptively
sfms =  'PASSAGE' # from 'PASSAGE', 'Popesso23', 'Shivaei15' and 'Whitaker14'; for binning by distance from SFMS
delta_sfh = 0.5 # delta in tform90 - tform10 parameter (in Gyr) in which to bin, unless binning adaptively
n_sfh_bins = 10 # number of bins in SFH parameter, adaptive, so that each bin contains approximately equal number of objects

# required_lines =['Hb', 'OIII', 'Ha', 'SII']
# required_lines =['OIII', 'Ha', 'SII']
# required_lines =['OIII', 'Ha']
#required_lines =['Hb', 'OIII', 'Ha']
required_lines =['OII', 'Hb', 'OIII', 'Ha']
# required_lines =['OII', 'OIII', 'Ha']
# required_lines =[]

passage_catalog = 'SED_fits_v1.3.2-photonly_cosmosweb.fits'
# passage_catalog = 'SED_fits_v1.0.2_cosmosweb.fits'
# passage_catalog = 'SED_fits_v1.0.3_best.fits'
# passage_catalog = 'SED_fits_v1.2.0_best.fits'

survey_for_morphology = 'passage' # choose between 'passage' or 'cweb' to grab the morhpological parameters from 

# --------------------------------------------------------------------------------------------------------------------
if __name__ == "__main__":
    args = parse_args()
    if not args.keep: plt.close('all')
    args.fontfactor = 1.5
    if args.re_limit is None: args.re_limit = 2.

    # ---------reading in the master SED catalog----------------
    passage_catalog_filename = args.output_dir / 'catalogs' / passage_catalog
    df_main, args = get_stacking_sample(passage_catalog_filename, args, required_lines=required_lines, sfms=sfms)

    # -----------making bins in various ways---------------------
    for method in methods:
        print(f'\nDoing method {method}')
        args.adaptive_bins, args.voronoi_bins, args.bin_by_sfh, args.bin_by_distance, args.bin_by_distance_mass = [False] * 5
        args.min_gal_per_bin = None

        if method.startswith('adaptive'): args.adaptive_bins = True
        if 'voronoi' in method: args.voronoi_bins = True
        elif 'sfh_mass' in method: args.bin_by_sfh_mass = True
        elif 'sfh' in method: args.bin_by_sfh = True
        elif 'distance_mass' in method: args.bin_by_distance_mass = True
        elif 'distance' in method: args.bin_by_distance = True
        if '_nmin' in method and args.min_gal_per_bin is None: args.min_gal_per_bin = 20

        df = df_main.copy()
        df, bin_list, args = get_binned_df(args, df=df, method_text=f'_{method}', required_lines=required_lines, sfms=sfms, plot_inc_hist=False)

        if 'voronoi' in method:
            bin_summary, centers_scaled, scaling = bin_list
        else:
            bin_summary, centers_scaled, scaling = [None] * 3

        # ------------plotting sample on SFMS--------------------------
        fig = plot_SFMS_bins(df, [method], [f'_{method}'], args, centers_scaled=centers_scaled, scaling=scaling, bin_summary=bin_summary, sfms=sfms)
        save_fig(fig, args.fig_dir, f'SFMS_binned.png', args) # saving the figure

        # ------------plotting sample properties distribution--------------------------
        fig, axes = plt.subplots(1, 5, figsize=(13., 3.), layout='constrained')
        axes[0].hist(df['redshift'], histtype='stepfilled', bins=20)
        axes[0] = annotate_axes(axes[0], 'Redshift', 'No. of galaxies', label=f'Total = {len(df)}', labelx=0.5, args=args)

        axes[1].hist(df['log_mass'], histtype='stepfilled', bins=20)
        axes[1] = annotate_axes(axes[1], r'$\log{(M_*/M_\odot)}$', '', args=args)

        axes[2].hist(df['log_sfr'], histtype='stepfilled', bins=20)
        axes[2] = annotate_axes(axes[2], r'$\log{(SFR M_\odot/yr)}$', '', args=args)

        axes[3].hist(df['re_kpc'], histtype='stepfilled', bins=20)
        axes[3] = annotate_axes(axes[3], r'R$_e$ (kpc)', '', args=args)

        axes[4].hist(df['re_arcsec'], histtype='stepfilled', bins=20)
        axes[4] = annotate_axes(axes[4], r'R$_e$ (arcseconds)', '', args=args)

        save_fig(fig, args.stacking_dir, f'redshift_mass_distribution.png', args) # saving the figure
        plt.close(fig)

    print(f'Completed in {timedelta(seconds=(datetime.now() - start_time).seconds)}')
