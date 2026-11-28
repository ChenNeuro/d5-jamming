"""Orthographic z-buffer renderer for spheres, shared by make_page_assets.py and make_hcp_assets.py."""
import numpy as np
from PIL import Image

# ----------------------------------------------------------------------------
# a small orthographic z-buffer renderer for spheres
# ----------------------------------------------------------------------------
class View:
    def __init__(self, phi_deg, eps_deg, width, height, scale, center):
        self.cp, self.sp = np.cos(np.radians(phi_deg)), np.sin(np.radians(phi_deg))
        self.ce, self.se = np.cos(np.radians(eps_deg)), np.sin(np.radians(eps_deg))
        self.W, self.H, self.scale = width, height, scale
        self.cx, self.cy = center

    def view_coords(self, x, y, z):
        X = x * self.cp + y * self.sp                 # screen right
        Yp = -x * self.sp + y * self.cp               # away from the camera, on the ground
        return X, z * self.ce + Yp * self.se, z * self.se - Yp * self.ce   # right, up, towards camera

    def pixel(self, x, y, z):
        X, Y, _ = self.view_coords(x, y, z)
        return ((X - self.cx) * self.scale + self.W / 2, self.H / 2 - (Y - self.cy) * self.scale)


def render(spheres, view, ss=2, zrange=(-0.5, 1.5), background=None):
    """spheres: iterable of (x, y, z, radius, rgb). Returns an RGB PIL image."""
    Wp, Hp, s = view.W * ss, view.H * ss, view.scale * ss
    if background is None:
        rgb = np.ones((Hp, Wp, 3), np.float32)
    else:
        rgb = np.asarray(background.resize((Wp, Hp), Image.LANCZOS), np.float32) / 255.0
        rgb = rgb.copy()
    zbuf = np.full((Hp, Wp), -1e9, np.float32)
    light = np.array([-0.45, 0.55, 0.70])
    light /= np.linalg.norm(light)
    half = light + np.array([0.0, 0.0, 1.0])
    half /= np.linalg.norm(half)
    for x, y, z, r, col in spheres:
        X, Y, D = view.view_coords(x, y, z)
        px = (X - view.cx) * s + Wp / 2
        py = Hp / 2 - (Y - view.cy) * s
        R = r * s
        x0, x1 = max(int(np.floor(px - R)), 0), min(int(np.ceil(px + R)) + 1, Wp)
        y0, y1 = max(int(np.floor(py - R)), 0), min(int(np.ceil(py + R)) + 1, Hp)
        if x0 >= x1 or y0 >= y1:
            continue
        U, V = np.meshgrid((np.arange(x0, x1) + 0.5 - px) / s, -(np.arange(y0, y1) + 0.5 - py) / s)
        q = r * r - U * U - V * V
        inside = q > 0
        nz = np.sqrt(np.where(inside, q, 0.0))
        depth = D + nz
        upd = inside & (depth > zbuf[y0:y1, x0:x1])
        if not upd.any():
            continue
        nu, nv, nd = U / r, V / r, nz / r
        diff = np.clip(nu * light[0] + nv * light[1] + nd * light[2], 0, 1)
        spec = np.clip(nu * half[0] + nv * half[1] + nd * half[2], 0, 1) ** 60
        height = z + r * (nv * view.ce + nd * view.se)            # world height of the surface point
        cue = 0.76 + 0.24 * np.clip((height - zrange[0]) / (zrange[1] - zrange[0]), 0, 1)
        shade = (0.42 + 0.58 * diff) * cue * (0.70 + 0.30 * np.sqrt(nd))
        c = np.clip(np.asarray(col)[None, None, :] * shade[..., None] + 0.22 * spec[..., None], 0, 1)
        rgb[y0:y1, x0:x1][upd] = c[upd]
        zbuf[y0:y1, x0:x1][upd] = depth[upd]
    img = Image.fromarray((rgb * 255 + 0.5).astype(np.uint8), "RGB")
    return img.resize((view.W, view.H), Image.LANCZOS)


def fit(spheres, phi_deg, eps_deg, width, height, margin=40):
    """A view whose frame contains every sphere with the given pixel margin."""
    v = View(phi_deg, eps_deg, width, height, 1.0, (0.0, 0.0))
    box = [np.inf, -np.inf, np.inf, -np.inf]
    for x, y, z, r, _ in spheres:
        X, Y, _d = v.view_coords(x, y, z)
        box = [min(box[0], X - r), max(box[1], X + r), min(box[2], Y - r), max(box[3], Y + r)]
    v.scale = min((width - 2 * margin) / (box[1] - box[0]), (height - 2 * margin) / (box[3] - box[2]))
    v.cx, v.cy = (box[0] + box[1]) / 2, (box[2] + box[3]) / 2
    return v


