# SPDX-License-Identifier: GPL-3.0-or-later
# FluidCraft -> Blender: builds a ready-to-render Blender scene from a FluidCraft export folder
# (scene.json + frames/*.fcm, written by FluidCraft's "Render in Blender"), renders it and makes
# the video. Runs inside Blender 4.0 or newer; needs nothing beyond Blender itself.
#
#   blender -b --factory-startup -P fluidcraft_blender.py -- <export folder> [build|render|encode]
#
#   build   make <folder>/scene.blend and stop (open it in Blender to look around and adjust)
#   render  build, save, and render every frame to <folder>/render/f00001.png ...
#   encode  turn <folder>/final/*.png (the renders with FluidCraft's colour bars) into
#           <folder>/<name>.mp4
#
# Run inside an open Blender (Scripting tab, or File > Import is not needed): set FOLDER below
# and press Run Script to build the scene in the current file.
#
# Each displayer of the FluidCraft scene is its own object and material: water for the free
# surface, paint for walls and parts, a colour ramp reading "fc_value" (the position on the
# colour scale, 0..1; -1 = no value) for field-coloured surfaces and tubes. Change a ramp to
# change the colours; the numbers on FluidCraft's colour bar stay right as long as the ramp keeps
# running from 0 to 1. Time steps are one mesh object per frame, shown only on their frame.

import array
import json
import math
import os
import struct
import sys

import bpy
from mathutils import Matrix, Vector

FOLDER = ""  # when run from Blender's text editor: the export folder

PROGRESS = "FLUIDCRAFT-PROGRESS"


def log(*a):
    print("fluidcraft:", *a, flush=True)


# ------------------------------------------------------------------ reading


def read_frame(path):
    """The meshes of one frame: [(group, positions, indices, values or None)]."""
    with open(path, "rb") as f:
        b = f.read()
    if b[:8] != b"FCMESH01":
        raise RuntimeError(path + " is not a FluidCraft frame")
    (n,) = struct.unpack_from("<I", b, 8)
    at = 12
    out = []
    for _ in range(n):
        g, nv, nt, flags = struct.unpack_from("<4I", b, at)
        at += 16
        pos = array.array("f")
        pos.frombytes(b[at : at + nv * 12])
        at += nv * 12
        idx = array.array("I")
        idx.frombytes(b[at : at + nt * 12])
        at += nt * 12
        vals = None
        if flags & 1:
            vals = array.array("f")
            vals.frombytes(b[at : at + nv * 4])
            at += nv * 4
        if sys.byteorder != "little":
            for a in (pos, idx, vals):
                if a is not None:
                    a.byteswap()
        out.append((g, pos, idx, vals))
    return out


def make_mesh(name, pos, idx, vals, smooth):
    nv = len(pos) // 3
    nt = len(idx) // 3
    me = bpy.data.meshes.new(name)
    me.vertices.add(nv)
    me.vertices.foreach_set("co", pos)
    me.loops.add(nt * 3)
    me.loops.foreach_set("vertex_index", idx)
    me.polygons.add(nt)
    me.polygons.foreach_set("loop_start", array.array("i", range(0, nt * 3, 3)))
    try:  # Blender < 4.0 wants the loop counts too
        me.polygons.foreach_set("loop_total", array.array("i", [3]) * nt)
    except Exception:
        pass
    me.update(calc_edges=True)
    if vals is not None:
        a = me.attributes.new("fc_value", "FLOAT", "POINT")
        a.data.foreach_set("value", vals)
    if smooth:
        if hasattr(me, "shade_smooth"):
            me.shade_smooth()
        else:
            me.polygons.foreach_set("use_smooth", array.array("b", [1]) * nt)
    return me


# ------------------------------------------------------------------ materials


def srgb_to_linear(c):
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4


def set_input(node, names, value):
    """Set the first input of `node` that exists among `names` (socket names change between
    Blender versions)."""
    for n in names:
        s = node.inputs.get(n)
        if s is not None:
            s.default_value = value
            return s
    return None


def new_material(name):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    bsdf = next(n for n in nt.nodes if n.type == "BSDF_PRINCIPLED")
    return m, nt, bsdf


def blend_alpha(m, alpha):
    if alpha < 0.999:
        if hasattr(m, "blend_method"):
            try:
                m.blend_method = "BLEND"
            except Exception:
                pass
        if hasattr(m, "surface_render_method"):
            try:
                m.surface_render_method = "BLENDED"
            except Exception:
                pass


def field_material(name, scale, alpha):
    """Colour from the "fc_value" attribute through a colour ramp made from FluidCraft's map."""
    m, nt, bsdf = new_material(name)
    attr = nt.nodes.new("ShaderNodeAttribute")
    attr.attribute_name = "fc_value"
    attr.location = (-900, 200)
    ramp = nt.nodes.new("ShaderNodeValToRGB")
    ramp.location = (-650, 250)
    cr = ramp.color_ramp
    stops = scale["stops"]
    cr.interpolation = "CONSTANT" if scale.get("constant") else "LINEAR"
    els = cr.elements
    while len(els) > 1:
        els.remove(els[-1])
    for i, (p, r, g, b) in enumerate(stops):
        e = els[0] if i == 0 else els.new(p)
        e.position = p
        e.color = (srgb_to_linear(r), srgb_to_linear(g), srgb_to_linear(b), 1.0)
    # no value (-1): neutral grey
    cmp = nt.nodes.new("ShaderNodeMath")
    cmp.operation = "LESS_THAN"
    cmp.inputs[1].default_value = -0.5
    cmp.location = (-650, -50)
    mix = nt.nodes.new("ShaderNodeMixRGB")
    mix.location = (-350, 150)
    mix.inputs[2].default_value = (0.22, 0.22, 0.22, 1.0)
    nt.links.new(attr.outputs["Fac"], ramp.inputs["Fac"])
    nt.links.new(attr.outputs["Fac"], cmp.inputs[0])
    nt.links.new(cmp.outputs[0], mix.inputs[0])
    nt.links.new(ramp.outputs["Color"], mix.inputs[1])
    nt.links.new(mix.outputs[0], bsdf.inputs["Base Color"])
    # a little of the colour as light, so the colours read in shadow as on the colour bar
    em = bsdf.inputs.get("Emission Color") or bsdf.inputs.get("Emission")
    if em is not None:
        nt.links.new(mix.outputs[0], em)
        set_input(bsdf, ["Emission Strength"], 0.15)
    set_input(bsdf, ["Roughness"], 0.45)
    set_input(bsdf, ["Coat Weight", "Clearcoat"], 0.3)
    set_input(bsdf, ["Alpha"], alpha)
    blend_alpha(m, alpha)
    return m


def paint_material(name, rgba, metallic=0.0, roughness=0.35):
    m, nt, bsdf = new_material(name)
    c = [srgb_to_linear(x) for x in rgba[:3]]
    set_input(bsdf, ["Base Color"], (c[0], c[1], c[2], 1.0))
    set_input(bsdf, ["Metallic"], metallic)
    set_input(bsdf, ["Roughness"], roughness)
    set_input(bsdf, ["Coat Weight", "Clearcoat"], 0.5)
    set_input(bsdf, ["Alpha"], rgba[3])
    blend_alpha(m, rgba[3])
    return m


def model_material(name, rgba, mat):
    """A 3D model's own material: its colour, roughness and metalness, and its glow (Ke)."""
    m = paint_material(name, rgba, metallic=mat.get("metallic", 0.0), roughness=mat.get("roughness", 0.45))
    e = mat.get("emission") or [0, 0, 0]
    strength = max(e)
    if strength > 0:
        bsdf = next(n for n in m.node_tree.nodes if n.type == "BSDF_PRINCIPLED")
        col = [srgb_to_linear(min(c / strength, 1.0)) for c in e]
        set_input(bsdf, ["Emission Color", "Emission"], (col[0], col[1], col[2], 1.0))
        set_input(bsdf, ["Emission Strength"], strength)
    return m


def water_material(name):
    m, nt, bsdf = new_material(name)
    set_input(bsdf, ["Base Color"], (0.35, 0.65, 0.7, 1.0))
    set_input(bsdf, ["Roughness"], 0.03)
    set_input(bsdf, ["IOR"], 1.333)
    set_input(bsdf, ["Transmission Weight", "Transmission"], 1.0)
    return m


def sea_material(name):
    """The open sea beyond the domain: dark, glossy water that reflects the sky."""
    m, nt, bsdf = new_material(name)
    set_input(bsdf, ["Base Color"], (0.01, 0.06, 0.08, 1.0))
    set_input(bsdf, ["Roughness"], 0.08)
    set_input(bsdf, ["Specular IOR Level", "Specular"], 0.5)
    set_input(bsdf, ["IOR"], 1.333)
    return m


def outline_material(name):
    m, nt, bsdf = new_material(name)
    set_input(bsdf, ["Base Color"], (0.05, 0.05, 0.06, 1.0))
    set_input(bsdf, ["Roughness"], 0.8)
    return m


def material_for(group, scales):
    role = group["role"]
    name = "FC " + group["name"]
    if role == "free_surface":
        return water_material(name)
    if role == "outline":
        return outline_material(name)
    if group.get("scale") is not None:
        return field_material(name, scales[group["scale"]], group["color"][3])
    if group.get("material"):
        return model_material(name, group["color"], group["material"])
    if role == "body":
        return paint_material(name, group["color"])
    return paint_material(name, group["color"], roughness=0.4)


# ------------------------------------------------------------------ the world


def look_at_matrix(eye, target, up):
    eye, target, up = Vector(eye), Vector(target), Vector(up)
    back = (eye - target).normalized()
    right = up.cross(back)
    if right.length < 1e-6:
        right = Vector((1, 0, 0)).cross(back) if abs(back.x) < 0.9 else Vector((0, 1, 0)).cross(back)
    right.normalize()
    upv = back.cross(right)
    m = Matrix.Identity(4)
    for i in range(3):
        m[i][0], m[i][1], m[i][2], m[i][3] = right[i], upv[i], back[i], eye[i]
    return m


def setup_camera(scene, cam):
    data = bpy.data.cameras.new("FluidCraft camera")
    obj = bpy.data.objects.new("FluidCraft camera", data)
    scene.collection.objects.link(obj)
    obj.matrix_world = look_at_matrix(cam["eye"], cam["target"], cam["up"])
    data.sensor_fit = "VERTICAL"
    if cam["fov_y"] > 0:
        data.type = "PERSP"
        data.angle_y = cam["fov_y"]
    else:
        data.type = "ORTHO"
        data.ortho_scale = cam["ortho_height"] * max(1.0, scene.render.resolution_x / scene.render.resolution_y)
    data.shift_x = cam.get("shift_x", 0.0)
    dist = (Vector(cam["eye"]) - Vector(cam["target"])).length
    data.clip_start = max(1e-4, dist * 1e-3)
    data.clip_end = dist * 100.0
    scene.camera = obj
    return obj


def add_light(scene, name, kind, energy, loc, target, size=None, color=(1, 1, 1)):
    data = bpy.data.lights.new(name, kind)
    data.energy = energy
    data.color = color
    if size is not None and hasattr(data, "size"):
        data.size = size
    obj = bpy.data.objects.new(name, data)
    scene.collection.objects.link(obj)
    obj.matrix_world = look_at_matrix(loc, target, (0, 0, 1))
    return obj


def world_nodes(scene):
    w = bpy.data.worlds.new("FluidCraft world")
    w.use_nodes = True
    scene.world = w
    return w.node_tree


def setup_studio(scene, lo, hi, background):
    centre = (Vector(lo) + Vector(hi)) / 2
    size = max((Vector(hi) - Vector(lo)).length, 1e-3)
    nt = world_nodes(scene)
    bg = nt.nodes.get("Background")
    c = background or (0.93, 0.94, 0.96)
    bg.inputs["Color"].default_value = (srgb_to_linear(c[0]), srgb_to_linear(c[1]), srgb_to_linear(c[2]), 1.0)
    bg.inputs["Strength"].default_value = 0.5
    # key, fill and rim area lights, scaled to the scene
    # (watts grow with the square of the distance, so the light on the scene stays the same)
    e = 30.0 * size * size
    add_light(scene, "Key light", "AREA", e, centre + Vector((-0.8, -1.0, 1.1)) * size, centre, size=0.6 * size)
    add_light(scene, "Fill light", "AREA", 0.35 * e, centre + Vector((-0.9, 1.1, 0.4)) * size, centre, size=0.8 * size)
    add_light(scene, "Rim light", "AREA", 0.5 * e, centre + Vector((1.2, 0.3, 0.9)) * size, centre, size=0.5 * size)
    # a floor just under everything, to catch shadows
    bpy.ops.mesh.primitive_plane_add(size=size * 20, location=(centre.x, centre.y, lo[2] - 0.002 * size))
    floor = bpy.context.active_object
    floor.name = "Floor"
    if hasattr(floor, "is_shadow_catcher"):
        floor.is_shadow_catcher = True
    floor.data.materials.append(paint_material("FC Floor", [0.9, 0.9, 0.9, 1.0], roughness=0.6))


def setup_ocean(scene, lo, hi, water_z):
    centre = (Vector(lo) + Vector(hi)) / 2
    size = max((Vector(hi) - Vector(lo)).length, 1e-3)
    # the sea goes on to the horizon beyond the computed free surface, just under it
    if water_z is not None:
        bpy.ops.mesh.primitive_plane_add(size=size * 200, location=(centre.x, centre.y, water_z - 0.01 * size))
        sea = bpy.context.active_object
        sea.name = "Open sea"
        sea.data.materials.append(sea_material("FC Open sea"))
    nt = world_nodes(scene)
    bg = nt.nodes.get("Background")
    sky = nt.nodes.new("ShaderNodeTexSky")
    ok = False
    for kind in ("NISHITA", "MULTIPLE_SCATTERING", "SINGLE_SCATTERING", "HOSEK_WILKIE"):
        try:
            sky.sky_type = kind
            ok = True
            break
        except Exception:
            continue
    if ok:
        for attr, v in (("sun_elevation", math.radians(35)), ("sun_rotation", math.radians(140)), ("altitude", 10.0)):
            if hasattr(sky, attr):
                try:
                    setattr(sky, attr, v)
                except Exception:
                    pass
        nt.links.new(sky.outputs["Color"], bg.inputs["Color"])
        bg.inputs["Strength"].default_value = 0.3
    else:
        bg.inputs["Color"].default_value = (0.45, 0.6, 0.85, 1.0)
    sun = add_light(scene, "Sun", "SUN", 4.0, centre + Vector((-1, -0.8, 1.2)), centre, color=(1.0, 0.96, 0.9))
    if hasattr(sun.data, "angle"):
        sun.data.angle = math.radians(1.0)


# ------------------------------------------------------------------ render settings


def gpu_on(scene):
    """Use the GPU for Cycles when there is one."""
    try:
        prefs = bpy.context.preferences.addons["cycles"].preferences
    except Exception:
        return False
    for kind in ("OPTIX", "CUDA", "HIP", "ONEAPI", "METAL"):
        try:
            prefs.compute_device_type = kind
            prefs.get_devices()
            devs = [d for d in prefs.devices if d.type == kind]
            if devs:
                for d in prefs.devices:
                    d.use = d.type == kind
                scene.cycles.device = "GPU"
                log("rendering on", kind, ", ".join(d.name for d in devs))
                return True
        except Exception:
            continue
    log("rendering on the CPU (no GPU Cycles can use)")
    return False


def set_engine(scene, quality, samples):
    if quality == "preview":
        for eng in ("BLENDER_EEVEE_NEXT", "BLENDER_EEVEE"):
            try:
                scene.render.engine = eng
                return
            except Exception:
                continue
    scene.render.engine = "CYCLES"
    scene.cycles.samples = samples
    # fewer fireflies: no caustics, bright indirect light clamped
    for attr, v in (("caustics_reflective", False), ("caustics_refractive", False), ("sample_clamp_indirect", 10.0), ("blur_glossy", 1.0)):
        try:
            setattr(scene.cycles, attr, v)
        except Exception:
            pass
    gpu = gpu_on(scene)
    # denoise with OpenImageDenoise (in Blender's own builds), else OptiX on an NVIDIA GPU
    try:
        import _cycles

        oidn = getattr(_cycles, "with_openimagedenoise", True)
    except Exception:
        oidn = True
    try:
        if oidn:
            scene.cycles.denoiser = "OPENIMAGEDENOISE"
            scene.cycles.use_denoising = True
        elif gpu and scene.cycles.device == "GPU":
            scene.cycles.denoiser = "OPTIX"
            scene.cycles.use_denoising = True
        else:
            scene.cycles.use_denoising = False
            scene.cycles.samples = samples * 2
    except Exception:
        scene.cycles.use_denoising = False


def set_view_transform(scene, look):
    """Studio look: "Standard", so field colours match FluidCraft's colour bar. Ocean look: AgX
    (Filmic in older Blender) for natural light, with more contrast."""
    names = ("Standard",) if look == "studio" else ("AgX", "Filmic")
    for vt in names:
        try:
            scene.view_settings.view_transform = vt
            break
        except Exception:
            continue
    if look != "studio":
        for lk in ("AgX - Punchy", "Punchy", "Filmic - Medium High Contrast", "Medium High Contrast"):
            try:
                scene.view_settings.look = lk
                break
            except Exception:
                continue


# ------------------------------------------------------------------ building


def build(folder):
    with open(os.path.join(folder, "scene.json"), encoding="utf-8") as f:
        man = json.load(f)
    scene = bpy.context.scene
    # start from an empty scene
    for o in list(scene.objects):
        bpy.data.objects.remove(o, do_unlink=True)
    r = man["render"]
    scene.render.resolution_x = r["width"]
    scene.render.resolution_y = r["height"]
    scene.render.resolution_percentage = 100
    scene.render.fps = r["fps"]
    frames = man["frames"]
    scene.frame_start = 1
    scene.frame_end = len(frames)
    # FLUIDCRAFT_SAMPLES overrides the quality's samples (quick test renders)
    samples = int(os.environ.get("FLUIDCRAFT_SAMPLES", r["samples"]))
    set_engine(scene, r["quality"], samples)
    set_view_transform(scene, man["look"])

    groups = man["groups"]
    scales = man["scales"]
    mats = [material_for(g, scales) for g in groups]
    root = bpy.data.collections.new("FluidCraft " + man["name"])
    scene.collection.children.link(root)
    cols = []
    for g in groups:
        c = bpy.data.collections.new(g["name"])
        root.children.link(c)
        cols.append(c)
        if g["role"] == "outline":
            c.hide_render = True

    many = len(frames) > 1
    water_zs = []
    for fi, fr in enumerate(frames):
        frame = fi + 1
        for g, pos, idx, vals in read_frame(os.path.join(folder, fr["file"])):
            grp = groups[g]
            name = "%s %05d" % (grp["name"], frame)
            me = make_mesh(name, pos, idx, vals, smooth=grp["role"] != "outline")
            me.materials.append(mats[g])
            obj = bpy.data.objects.new(name, me)
            cols[g].objects.link(obj)
            if frame == 1 and grp["role"] == "free_surface" and len(pos) >= 3:
                zs = pos[2::3]
                water_zs.append(sum(zs) / len(zs))
            obj["fluidcraft_step"] = fr["step"]
            obj["fluidcraft_time_s"] = fr["time_s"]
            if many:
                # shown on its own frame only (keys hold until the next one)
                for f, hidden in ((frame - 1, True), (frame, False), (frame + 1, True)):
                    if f < 1:
                        continue
                    obj.hide_render = hidden
                    obj.hide_viewport = hidden
                    obj.keyframe_insert("hide_render", frame=f)
                    obj.keyframe_insert("hide_viewport", frame=f)
        print(PROGRESS, "build", frame, len(frames), flush=True)

    water_z = sum(water_zs) / len(water_zs) if water_zs else None
    lo, hi = man["bounds"] if man.get("bounds") else ([-1, -1, -1], [1, 1, 1])
    setup_camera(scene, man["camera"])
    if man["look"] == "ocean":
        setup_ocean(scene, lo, hi, water_z)
    else:
        setup_studio(scene, lo, hi, man.get("background"))
    scene.frame_set(1)
    return man


def render(folder, man):
    scene = bpy.context.scene
    out = os.path.join(folder, "render")
    os.makedirs(out, exist_ok=True)
    scene.render.image_settings.file_format = "PNG"
    scene.render.image_settings.color_mode = "RGB"
    scene.render.filepath = os.path.join(out, "f#####")
    n = len(man["frames"])

    def done(sc, *_):
        print(PROGRESS, "render", sc.frame_current, n, flush=True)

    bpy.app.handlers.render_post.append(done)
    bpy.ops.render.render(animation=True)


def encode(folder):
    with open(os.path.join(folder, "scene.json"), encoding="utf-8") as f:
        man = json.load(f)
    src = os.path.join(folder, "final")
    files = sorted(x for x in os.listdir(src) if x.endswith(".png"))
    if not files:
        raise RuntimeError("no pictures in " + src)
    scene = bpy.context.scene
    for o in list(scene.objects):
        bpy.data.objects.remove(o, do_unlink=True)
    r = man["render"]
    scene.render.resolution_x = r["width"]
    scene.render.resolution_y = r["height"]
    scene.render.resolution_percentage = 100
    scene.render.fps = r["fps"]
    # the pictures already carry their colours: show them as they are
    try:
        scene.view_settings.view_transform = "Standard"
    except Exception:
        pass
    se = scene.sequence_editor_create()
    strips = getattr(se, "strips", None) or getattr(se, "sequences")
    s = strips.new_image("FluidCraft", os.path.join(src, files[0]), 1, 1)
    for x in files[1:]:
        s.elements.append(x)
    scene.frame_start = 1
    scene.frame_end = len(files)
    im = scene.render.image_settings
    if hasattr(im, "media_type"):
        try:
            im.media_type = "VIDEO"
        except Exception:
            pass
    im.file_format = "FFMPEG"
    ff = scene.render.ffmpeg
    ff.format = "MPEG4"
    ff.codec = "H264"
    try:
        ff.constant_rate_factor = "HIGH"
    except Exception:
        pass
    safe = "".join(ch if ch.isalnum() or ch in "-_ " else "_" for ch in man["name"]).strip() or "fluidcraft"
    path = os.path.join(folder, safe + ".mp4")
    scene.render.filepath = path
    scene.render.use_file_extension = False
    scene.render.use_sequencer = True
    bpy.ops.render.render(animation=True)
    print(PROGRESS, "video", path, flush=True)


def main():
    argv = sys.argv[sys.argv.index("--") + 1 :] if "--" in sys.argv else []
    folder = os.path.abspath(argv[0]) if argv else FOLDER
    mode = argv[1] if len(argv) > 1 else "build"
    if not folder or not os.path.exists(os.path.join(folder, "scene.json")):
        raise SystemExit("fluidcraft: give the export folder (the one with scene.json)")
    if mode == "encode":
        encode(folder)
        return
    man = build(folder)
    if bpy.app.background:
        bpy.ops.wm.save_as_mainfile(filepath=os.path.join(folder, "scene.blend"))
        log("saved", os.path.join(folder, "scene.blend"))
    if mode == "render":
        render(folder, man)


if __name__ == "__main__":
    main()
