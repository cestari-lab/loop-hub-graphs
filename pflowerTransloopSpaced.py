#!/usr/bin/env python3
import argparse
import os
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.lines import Line2D
import networkx as nx

def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Unified chromatin diagram with hubs aligned down the center spine and petals fanning outward."
    )
    parser.add_argument('-i', '--cis_input', required=True, help="Path to input 6-column cis-loop file.")
    parser.add_argument('-t', '--trans_input', required=True, help="Path to input 7-column trans-contact file.")
    parser.add_argument('-s', '--sizes', required=True, help="Path to chromosome sizes file.")
    parser.add_argument('-p', '--ptus', default=None, help="Path to your 6-column PTU coordinates file.")
    parser.add_argument('-o', '--output', default=None, help="Output image filename.")
    parser.add_argument('-c', '--chroms', nargs='+', default=None, help="Space-separated list of chromosomes to display.")
    parser.add_argument('--label_loops', action='store_true', help="Toggle flag to print genomic coordinate ranges.")
    parser.add_argument('--label_ptus', action='store_true', help="Toggle flag to print PTU ID text strings.")
    return parser.parse_args()

def main():
    args = parse_arguments()
    
    # 1. Load data files
    if not os.path.exists(args.sizes):
        print(f"Error: Sizes file '{args.sizes}' missing.")
        sys.exit(1)
    sizes_df = pd.read_csv(args.sizes, sep=r'\s+', header=None, names=['chrom', 'size'])
    chrom_sizes = dict(zip(sizes_df['chrom'], sizes_df['size']))

    cis_cols = ['chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2']
    cis_raw = pd.read_csv(args.cis_input, sep=r'\s+', header=None, usecols=range(6), names=cis_cols)
    cis_raw['anchor1'] = (cis_raw['start1'] + cis_raw['end1']) / 2
    cis_raw['anchor2'] = (cis_raw['start2'] + cis_raw['end2']) / 2

    trans_cols = ['chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2', 'score']
    trans_raw = pd.read_csv(args.trans_input, sep=r'\s+', header=None, usecols=range(7), names=trans_cols)
    trans_raw['anchor1'] = (trans_raw['start1'] + trans_raw['end1']) / 2
    trans_raw['anchor2'] = (trans_raw['start2'] + trans_raw['end2']) / 2

    if args.chroms:
        cis_df = cis_raw[cis_raw['chrom1'].isin(args.chroms) & cis_raw['chrom2'].isin(args.chroms)].copy()
        trans_df = trans_raw[trans_raw['chrom1'].isin(args.chroms) & trans_raw['chrom2'].isin(args.chroms)].copy()
        all_chroms = sorted(list(set(args.chroms)))
    else:
        cis_df = cis_raw.copy()
        trans_df = trans_raw.copy()
        all_chroms = sorted(list(set(cis_raw['chrom1'].tolist() + trans_raw['chrom1'].tolist() + trans_raw['chrom2'].tolist())))

    if not all_chroms:
        print("Error: No data found matching filters.")
        sys.exit(1)

    ptus_df = None
    if args.ptus and os.path.exists(args.ptus):
        ptu_cols = ['chrom', 'start', 'end', 'ptu_id', 'score', 'strand']
        ptus_df = pd.read_csv(args.ptus, sep=r'\s+', header=None, usecols=range(6), names=ptu_cols)

    # 2. Setup Canvas Layout 
    fig, ax = plt.subplots(figsize=(22, 14)) # Slightly expanded canvas grid for wide spacing
    num_points = 120
    chrom_y_positions = {chrom: -7.5 * idx for idx, chrom in enumerate(all_chroms)} # Increased vertical step
    
    LEFT_X = -2.5
    RIGHT_X = 2.5
    
    x_points, y_points = [-14.0, 14.0], [-2.0, 2.0]
    hub_coords = {}

    # NEW CONFIG: Control horizontal spacing between hubs on the same chromosome
    HUB_SPACING = 2.5

    # 3. Draw Alternating Zigzag Chromosome Flowers
    for idx, chrom in enumerate(all_chroms):
        chrom_cis = cis_df[cis_df['chrom1'] == chrom]
        cy = chrom_y_positions[chrom]
        chrom_len = chrom_sizes.get(chrom, 1e6)
        
        on_left = (idx % 2 == 0)
        cx = LEFT_X if on_left else RIGHT_X
        
        if chrom_cis.empty:
            hub_coords[chrom] = (cx, cy)
            # Standalone baseline if empty
            xlims = [-12.0, LEFT_X] if on_left else [RIGHT_X, 12.0]
            ax.plot(xlims, [cy, cy], color='#BDC3C7', linewidth=2, linestyle='--', zorder=1)
            tag_x = -12.3 if on_left else 12.3
            ha_align = 'right' if on_left else 'left'
            ax.text(tag_x, cy, chrom.split('_')[-1], fontsize=18, weight='bold', ha=ha_align, va='center', color='#34495E')
            continue
            
        G = nx.Graph()
        for _, r in chrom_cis.iterrows():
            G.add_edge(int(r['anchor1']), int(r['anchor2']))
        
        # Sort hubs based on their leftmost genomic coordinate to order them left-to-right on canvas
        hubs = sorted(list(nx.connected_components(G)), key=lambda h: min(h))
        num_hubs = len(hubs)

        # Calculate dynamic horizontal limits for the backbone line based on how many hubs exist
        if on_left:
            # Hubs march leftward from LEFT_X: e.g., cx, cx - 2.5, cx - 5.0
            furthest_x = cx - ((num_hubs - 1) * HUB_SPACING)
            xlims = [furthest_x - 4.0, cx]
            tag_x = furthest_x - 4.3
            ha_align = 'right'
        else:
            # Hubs march rightward from RIGHT_X: e.g., cx, cx + 2.5, cx + 5.0
            furthest_x = cx + ((num_hubs - 1) * HUB_SPACING)
            xlims = [cx, furthest_x + 4.0]
            tag_x = furthest_x + 4.3
            ha_align = 'left'

        # Draw the continuous backbone line matching the current total hub width
        ax.plot(xlims, [cy, cy], color='#BDC3C7', linewidth=2, linestyle='--', zorder=1)
        #ax.text(tag_x, cy, chrom.split('_')[-1], fontsize=40, weight='bold', ha=ha_align, va='center', color='#34495E')
        
        for h_idx, hub in enumerate(hubs):
            # Apply the expanded layout space rule uniformly
            h_offset = -(h_idx * HUB_SPACING) if on_left else (h_idx * HUB_SPACING)
            cx_hub = cx + h_offset
            
            circle = patches.Circle((cx_hub, cy), radius=0.55, facecolor='#A8E6CF', alpha=0.8, zorder=5)
            ax.add_patch(circle)
            
            # Label hubs directly above them to prevent overlapping labels
            ax.text(cx_hub, cy + 1.2, f"H{h_idx+1}", fontsize=40, weight='bold', color="#1C1F1D", ha='center', va='bottom')
            
            for node in hub:
                hub_coords[f"{chrom}:{node}"] = (cx_hub, cy)
            
            # Fallback coordinate assignment
            if h_idx == 0:
                hub_coords[chrom] = (cx_hub, cy)
                
            loop_counter = 0
            # Get loops belonging exclusively to this specific hub
            hub_loops = chrom_cis[chrom_cis['anchor1'].isin(hub) | chrom_cis['anchor2'].isin(hub)]
            total_loops_in_hub = len(hub_loops)

            for _, row in hub_loops.iterrows():
                a1, a2 = int(row['anchor1']), int(row['anchor2'])
                t = np.linspace(0, np.pi, num_points)
                
                # Dynamic petal arrangement fanning into space safely
                if on_left:
                    alpha = np.linspace(0.55 * np.pi, 1.45 * np.pi, max(1, total_loops_in_hub))[loop_counter]
                else:
                    alpha = np.linspace(-0.45 * np.pi, 0.45 * np.pi, max(1, total_loops_in_hub))[loop_counter]
                loop_counter += 1
                
                seg_len = abs(a2 - a1)
                petal_w = 1.0 + (seg_len / chrom_len) * 5.0
                x_raw = petal_w * np.cos(t/2) * np.sin(t)
                y_raw = petal_w * np.sin(t)
                
                x_coords = cx_hub + x_raw * np.cos(alpha) - y_raw * np.sin(alpha)
                y_coords = cy + x_raw * np.sin(alpha) + y_raw * np.cos(alpha)
                
                x_points.extend(x_coords)
                y_points.extend(y_coords)
                
                ax.plot(x_coords, y_coords, color="#242525", linewidth=1.5, alpha=0.4, zorder=3)

                # Optional loop label positioning rules
                if args.label_loops:
                    mid_idx = int(num_points / 2)
                    lbl_txt = f"{int(min(a1,a2)/1e3)}k-{int(max(a1,a2)/1e3)}k"
                    ax.text(x_coords[mid_idx], y_coords[mid_idx], lbl_txt, fontsize=7, color='#7F8C8D', ha='center', va='center')

    # 4. Draw Trans Linker Lines Down the Central Corridor Channel
    # (Left unchanged to preserve your original trans plotting logic)
    for _, row in trans_df.iterrows():
        ch1, ch2 = row['chrom1'], row['chrom2']
        anc1, anc2 = int(row['anchor1']), int(row['anchor2'])
        
        k1 = f"{ch1}:{anc1}"
        k2 = f"{ch2}:{anc2}"
        
        p1 = hub_coords.get(k1, hub_coords.get(ch1))
        p2 = hub_coords.get(k2, hub_coords.get(ch2))
        
        if p1 and p2:
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color='#9B59B6', linewidth=1.2, alpha=0.3, zorder=2, linestyle=':')

    # Final visual canvas properties adjustments
    ax.set_xlim(-15, 15)
    ax.set_ylim(min(chrom_y_positions.values()) -8, 5)
    ax.axis('off')
    
    if args.output:
        plt.savefig(args.output, dpi=300, bbox_inches='tight')
        print(f"Diagram successfully exported to: {args.output}")
    else:
        plt.show()

if __name__ == '__main__':
    main()
