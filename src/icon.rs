// Copyright (C) 2026 CRV Science Network (https://crvscience.com)
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <https://gnu.org>.

#![forbid(unsafe_code)]

//! Embedded procedural RGBA window icon (`ViewportBuilder::with_icon`) matching `assets/genbank-vault.ico`.

fn blend_px(buf: &mut [u8], idx: usize, r: f32, g: f32, b: f32, a: f32) {
    let alpha = a.clamp(0.0, 1.0);
    if alpha <= 0.001 {
        return;
    }
    let da = f32::from(buf[idx + 3]) / 255.0;
    let out_a = alpha + da * (1.0 - alpha);
    if out_a <= 1e-5 {
        return;
    }
    let br = f32::from(buf[idx]);
    let bg = f32::from(buf[idx + 1]);
    let bb = f32::from(buf[idx + 2]);
    buf[idx] = ((r * alpha + br * da * (1.0 - alpha)) / out_a)
        .round()
        .clamp(0.0, 255.0) as u8;
    buf[idx + 1] = ((g * alpha + bg * da * (1.0 - alpha)) / out_a)
        .round()
        .clamp(0.0, 255.0) as u8;
    buf[idx + 2] = ((b * alpha + bb * da * (1.0 - alpha)) / out_a)
        .round()
        .clamp(0.0, 255.0) as u8;
    buf[idx + 3] = (out_a * 255.0).round().clamp(0.0, 255.0) as u8;
}

fn sd_rounded_box(px: f32, py: f32, bx: f32, by: f32, r: f32) -> f32 {
    let qx = px.abs() - bx + r;
    let qy = py.abs() - by + r;
    qx.max(0.0).hypot(qy.max(0.0)) + qx.max(qy).min(0.0) - r
}

fn dist_point_to_segment(px: f32, py: f32, ax: f32, ay: f32, bx: f32, by: f32) -> f32 {
    let vx = bx - ax;
    let vy = by - ay;
    let wx = px - ax;
    let wy = py - ay;
    let len_sq = vx * vx + vy * vy;
    let t = if len_sq <= 1e-8 {
        0.0
    } else {
        ((wx * vx + wy * vy) / len_sq).clamp(0.0, 1.0)
    };
    let dx = px - (ax + t * vx);
    let dy = py - (ay + t * vy);
    dx.hypot(dy)
}

/// Renders an anti-aliased `size x size` RGBA GenBankVault badge matching `assets/genbank-vault.ico`.
pub fn render_genbank_vault_rgba(size: usize) -> Vec<u8> {
    let mut buf = vec![0u8; size * size * 4];
    let aa = 2.2 / (size as f32).max(1.0);
    let border_w = 0.042;
    let amp = 0.28_f32;
    let freq = 4.6_f32;
    let strand_half_w = 0.075_f32;
    let rung_ys = [-0.52_f32, -0.31, -0.10, 0.10, 0.31, 0.52];

    for py in 0..size {
        let y = ((py as f32 + 0.5) / size as f32) * 2.0 - 1.0;
        for px in 0..size {
            let x = ((px as f32 + 0.5) / size as f32) * 2.0 - 1.0;
            let idx = (py * size + px) * 4;

            let box_d = sd_rounded_box(x, y, 0.88, 0.88, 0.24);
            if box_d >= aa {
                continue;
            }
            let bg_a = (0.5 - box_d / aa).clamp(0.0, 1.0);
            let grad = (y + 1.0) * 0.5;
            blend_px(
                &mut buf,
                idx,
                11.0 + 7.0 * (1.0 - grad),
                21.0 + 17.0 * grad,
                38.0 + 22.0 * (1.0 - grad),
                bg_a,
            );
            if box_d.abs() < border_w {
                blend_px(
                    &mut buf,
                    idx,
                    20.0,
                    184.0,
                    166.0,
                    (1.0 - box_d.abs() / border_w) * 0.90 * bg_a,
                );
            }

            // Subtle vault reticle circle behind the double helix
            let ring_d = (x.hypot(y) - 0.60).abs();
            if ring_d < 0.028 + aa {
                let ra = (0.5 + (0.022 - ring_d) / aa).clamp(0.0, 1.0);
                blend_px(&mut buf, idx, 56.0, 189.0, 248.0, ra * 0.24);
            }

            if y.abs() <= 0.68 {
                let x_a = amp * (y * freq).sin();
                let x_b = -x_a;

                // Horizontal base-pair rungs connecting the two strands
                for (ri, &ry) in rung_ys.iter().enumerate() {
                    let rx_a = amp * (ry * freq).sin();
                    let rx_b = -rx_a;
                    let lo = rx_a.min(rx_b);
                    let hi = rx_a.max(rx_b);
                    if hi - lo > 0.08 {
                        let rd = dist_point_to_segment(x, y, lo, ry, hi, ry);
                        if rd < 0.036 + aa {
                            let ra = (0.5 + (0.030 - rd) / aa).clamp(0.0, 1.0);
                            let rung_col = if ri % 2 == 0 {
                                [250.0, 204.0, 21.0]
                            } else {
                                [147.0, 197.0, 253.0]
                            };
                            blend_px(&mut buf, idx, rung_col[0], rung_col[1], rung_col[2], ra * 0.92);
                        }
                    }
                }

                // Back-to-front depth order at helical crossover
                let cos_depth = (y * freq).cos();
                let slope = (amp * freq * cos_depth).hypot(1.0);
                let d_a = (x - x_a).abs() / slope;
                let d_b = (x - x_b).abs() / slope;

                let end_fade = ((0.68 - y.abs()) / 0.08).clamp(0.0, 1.0);
                let mut draw_strand = |d: f32, rgb: [f32; 3], depth_mul: f32| {
                    if d < strand_half_w + aa {
                        let sa = (0.5 + (strand_half_w - d) / aa).clamp(0.0, 1.0) * end_fade;
                        blend_px(
                            &mut buf,
                            idx,
                            rgb[0] * depth_mul,
                            rgb[1] * depth_mul,
                            rgb[2] * depth_mul,
                            sa,
                        );
                    }
                };

                if cos_depth >= 0.0 {
                    draw_strand(d_b, [52.0, 211.0, 153.0], 0.78);
                    draw_strand(d_a, [34.0, 211.0, 238.0], 1.0);
                } else {
                    draw_strand(d_a, [34.0, 211.0, 238.0], 0.78);
                    draw_strand(d_b, [52.0, 211.0, 153.0], 1.0);
                }
            }
        }
    }

    buf
}

/// Returns the 64x64 RGBA application icon for `ViewportBuilder::with_icon`.
pub fn app_egui_icon() -> egui::IconData {
    egui::IconData {
        rgba: render_genbank_vault_rgba(64),
        width: 64,
        height: 64,
    }
}
