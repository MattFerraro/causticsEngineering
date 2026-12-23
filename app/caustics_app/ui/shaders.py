"""GLSL 330 Core shader programs for the native Caustics Engineering viewport."""

from __future__ import annotations

# ---------------------------------------------------------------------------
# Background Gradient Shader (fullscreen triangle, depth write off)
# ---------------------------------------------------------------------------
BG_VERT = """#version 330 core
out vec2 v_uv;
void main() {
    vec2 pos = vec2((gl_VertexID == 1) ? 3.0 : -1.0,
                    (gl_VertexID == 2) ? 3.0 : -1.0);
    v_uv = pos * 0.5 + 0.5;
    gl_Position = vec4(pos, 0.9999, 1.0);
}
"""

BG_FRAG = """#version 330 core
in vec2 v_uv;
out vec4 fragColor;
uniform vec3 u_color_bottom;
uniform vec3 u_color_top;
uniform float u_vignette;
void main() {
    float t = smoothstep(0.0, 1.0, v_uv.y);
    vec3 col = mix(u_color_bottom, u_color_top, t);
    vec2 d = (v_uv - 0.5) * 2.0;
    float vig = 1.0 - clamp(dot(d, d) * u_vignette, 0.0, 0.45);
    fragColor = vec4(col * vig, 1.0);
}
"""

# ---------------------------------------------------------------------------
# Shadow Depth Pass Shader
# ---------------------------------------------------------------------------
SHADOW_VERT = """#version 330 core
layout(location = 0) in vec3 a_pos;
uniform mat4 u_light_vp;
void main() {
    gl_Position = u_light_vp * vec4(a_pos, 1.0);
}
"""

SHADOW_FRAG = """#version 330 core
void main() {
    // Depth written automatically to shadow map FBO
}
"""

# ---------------------------------------------------------------------------
# Wireframe / Depth-Occluded Fill Shader
# ---------------------------------------------------------------------------
SIMPLE_VERT = """#version 330 core
layout(location = 0) in vec3 a_pos;
uniform mat4 u_mvp;
void main() {
    gl_Position = u_mvp * vec4(a_pos, 1.0);
}
"""

SIMPLE_FRAG = """#version 330 core
uniform vec4 u_color;
out vec4 fragColor;
void main() {
    fragColor = u_color;
}
"""

# ---------------------------------------------------------------------------
# Vertices Point Cloud Shader (height-tinted anti-aliased discs)
# ---------------------------------------------------------------------------
POINTS_VERT = """#version 330 core
layout(location = 0) in vec3 a_pos;
uniform mat4 u_mvp;
uniform float u_point_size;
uniform float u_y_min;
uniform float u_y_max;
out float v_h;
void main() {
    gl_Position = u_mvp * vec4(a_pos, 1.0);
    gl_PointSize = u_point_size;
    float denom = max(u_y_max - u_y_min, 1e-5);
    v_h = clamp((a_pos.y - u_y_min) / denom, 0.0, 1.0);
}
"""

POINTS_FRAG = """#version 330 core
in float v_h;
out vec4 fragColor;
void main() {
    vec2 c = gl_PointCoord - 0.5;
    float r = length(c);
    if (r > 0.5) discard;
    float alpha = smoothstep(0.5, 0.30, r);
    // Cool cyan base -> bright sky -> warm amber peaks
    vec3 low = vec3(0.18, 0.55, 0.85);
    vec3 mid = vec3(0.32, 0.84, 0.98);
    vec3 high = vec3(0.99, 0.78, 0.32);
    vec3 col = v_h < 0.55 ? mix(low, mid, v_h / 0.55) : mix(mid, high, (v_h - 0.55) / 0.45);
    fragColor = vec4(col, alpha * 0.95);
}
"""

# ---------------------------------------------------------------------------
# Solid Object Shader (Normal / High Contrast + Optional PCF Soft Shadows)
# ---------------------------------------------------------------------------
SOLID_VERT = """#version 330 core
layout(location = 0) in vec3 a_pos;
layout(location = 1) in vec3 a_normal;
uniform mat4 u_mvp;
uniform mat4 u_light_vp;
out vec3 v_world_pos;
out vec3 v_normal;
out vec4 v_light_space_pos;
void main() {
    v_world_pos = a_pos;
    v_normal = normalize(a_normal);
    v_light_space_pos = u_light_vp * vec4(a_pos, 1.0);
    gl_Position = u_mvp * vec4(a_pos, 1.0);
}
"""

SOLID_FRAG = """#version 330 core
in vec3 v_world_pos;
in vec3 v_normal;
in vec4 v_light_space_pos;
out vec4 fragColor;

uniform vec3 u_cam_pos;
uniform vec3 u_light_dir;        // pointing FROM surface TOWARD light
uniform int u_high_contrast;
uniform int u_shadows_enabled;
uniform sampler2D u_shadow_map;

float computeShadow(vec4 lightSpacePos, vec3 N, vec3 L) {
    vec3 proj = lightSpacePos.xyz / lightSpacePos.w;
    proj = proj * 0.5 + 0.5;
    if (proj.z > 1.0 || proj.x < 0.0 || proj.x > 1.0 || proj.y < 0.0 || proj.y > 1.0) {
        return 1.0;
    }
    float bias = max(0.004 * (1.0 - max(dot(N, L), 0.0)), 0.0008);
    vec2 texelSize = 1.0 / textureSize(u_shadow_map, 0);
    float lit = 0.0;
    for (int x = -1; x <= 1; ++x) {
        for (int y = -1; y <= 1; ++y) {
            float d = texture(u_shadow_map, proj.xy + vec2(x, y) * texelSize).r;
            lit += (proj.z - bias <= d) ? 1.0 : 0.0;
        }
    }
    return lit / 9.0;
}

void main() {
    vec3 N = normalize(v_normal);
    vec3 V = normalize(u_cam_pos - v_world_pos);
    vec3 L = normalize(u_light_dir);
    float shadow = (u_shadows_enabled == 1) ? computeShadow(v_light_space_pos, N, L) : 1.0;

    if (u_high_contrast == 1) {
        // Dramatic grazing raking light to accentuate subtle caustic micro-relief
        vec3 baseCol = vec3(0.84, 0.87, 0.91);
        float ndl = max(dot(N, L), 0.0);
        // Sculpted contrast curve emphasizing subtle surface normal variations
        float diff = pow(ndl, 0.90) * 1.18 * shadow;
        vec3 H = normalize(L + V);
        float spec = pow(max(dot(N, H), 0.0), 56.0) * 0.45 * shadow;
        // Subtle grazing rim so shadowed edges stay readable
        float rim = pow(1.0 - max(dot(N, V), 0.0), 3.0) * 0.14;
        // Contrast boost driven by normal deviation on the top sculpted surface
        float topMask = smoothstep(0.6, 0.9, N.y);
        float reliefSign = clamp(dot(N.xz, normalize(L.xz)) * 3.8, -0.45, 0.45) * topMask;
        float amb = 0.055;
        vec3 col = baseCol * (amb + diff + reliefSign * 0.35 * shadow) + vec3(spec) + vec3(0.32, 0.55, 0.82) * rim;
        col = col / (1.0 + 0.24 * max(col, vec3(0.0)));
        col = smoothstep(0.0, 0.98, clamp(col, 0.0, 1.0));
        fragColor = vec4(col, 1.0);
    } else {
        // Balanced neutral alabaster studio lighting with clear relief readability
        vec3 baseCol = vec3(0.64, 0.68, 0.74);
        float ndl = max(dot(N, L), 0.0);
        vec3 fillDir = normalize(vec3(-0.68, 0.35, -0.58));
        float fill = max(dot(N, fillDir), 0.0) * 0.22;
        vec3 hemi = mix(vec3(0.10, 0.12, 0.16), vec3(0.24, 0.28, 0.34), N.y * 0.5 + 0.5);
        vec3 H = normalize(L + V);
        float spec = pow(max(dot(N, H), 0.0), 42.0) * 0.26 * shadow;
        float rim = pow(1.0 - max(dot(N, V), 0.0), 3.8) * 0.12;
        vec3 col = baseCol * (hemi + vec3(0.95, 0.92, 0.87) * ndl * 0.82 * shadow + vec3(0.70, 0.82, 1.0) * fill);
        col += vec3(spec) + vec3(0.55, 0.74, 0.96) * rim;
        col = col / (1.0 + 0.18 * col);
        fragColor = vec4(clamp(col, 0.0, 1.0), 1.0);
    }
}
"""

# ---------------------------------------------------------------------------
# Ground Plane Shader (Studio Grid + Optical Calibration Checkerboard + Shadows)
# ---------------------------------------------------------------------------
GROUND_VERT = """#version 330 core
layout(location = 0) in vec3 a_pos;
uniform mat4 u_mvp;
uniform mat4 u_light_vp;
out vec3 v_world_pos;
out vec4 v_light_space_pos;
void main() {
    v_world_pos = a_pos;
    v_light_space_pos = u_light_vp * vec4(a_pos, 1.0);
    gl_Position = u_mvp * vec4(a_pos, 1.0);
}
"""

GROUND_FRAG = """#version 330 core
in vec3 v_world_pos;
in vec4 v_light_space_pos;
out vec4 fragColor;

uniform int u_mode;             // 0 = studio grid, 1 = optical calibration board
uniform int u_shadows_enabled;
uniform int u_high_contrast;
uniform sampler2D u_shadow_map;

float computeShadow(vec4 lightSpacePos) {
    vec3 proj = lightSpacePos.xyz / lightSpacePos.w;
    proj = proj * 0.5 + 0.5;
    if (proj.z > 1.0 || proj.x < 0.0 || proj.x > 1.0 || proj.y < 0.0 || proj.y > 1.0) {
        return 1.0;
    }
    float bias = 0.0018;
    vec2 texelSize = 1.0 / textureSize(u_shadow_map, 0);
    float lit = 0.0;
    for (int x = -1; x <= 1; ++x) {
        for (int y = -1; y <= 1; ++y) {
            float d = texture(u_shadow_map, proj.xy + vec2(x, y) * texelSize).r;
            lit += (proj.z - bias <= d) ? 1.0 : 0.0;
        }
    }
    return lit / 9.0;
}

float gridLine(vec2 coord, float width) {
    vec2 g = abs(fract(coord - 0.5) - 0.5) / max(fwidth(coord), 1e-4);
    float line = min(g.x, g.y);
    return 1.0 - min(line / width, 1.0);
}

void main() {
    float r = length(v_world_pos.xz);
    float fade = 1.0 - smoothstep(5.5, 13.0, r);
    if (fade <= 0.001) discard;

    float shadow = (u_shadows_enabled == 1) ? computeShadow(v_light_space_pos) : 1.0;

    if (u_mode == 1) {
        // Optical calibration checkerboard beneath transparent acrylic so refraction pops
        vec2 c = v_world_pos.xz * 3.0;
        vec2 f = floor(c);
        float chk = mod(f.x + f.y, 2.0);
        vec3 colA = vec3(0.14, 0.17, 0.23);
        vec3 colB = vec3(0.28, 0.34, 0.44);
        vec3 col = mix(colA, colB, chk);
        float fine = gridLine(v_world_pos.xz * 6.0, 1.1);
        col = mix(col, vec3(0.42, 0.58, 0.78), fine * 0.28);
        // Subtle radial accent ring around artifact
        float ring = smoothstep(0.03, 0.0, abs(r - 1.55));
        col = mix(col, vec3(0.22, 0.74, 0.97), ring * 0.35);
        col *= mix(0.55, 1.0, shadow);
        fragColor = vec4(col, fade * 0.96);
    } else {
        vec3 floorBase = (u_high_contrast == 1) ? vec3(0.055, 0.062, 0.078) : vec3(0.095, 0.108, 0.138);
        float minor = gridLine(v_world_pos.xz * 2.0, 1.0);
        float major = gridLine(v_world_pos.xz * 0.5, 1.3);
        vec3 col = floorBase;
        col = mix(col, vec3(0.18, 0.22, 0.30), minor * 0.40);
        col = mix(col, vec3(0.26, 0.36, 0.50), major * 0.55);
        float shadowStrength = (u_high_contrast == 1) ? 0.80 : 0.55;
        col *= mix(1.0 - shadowStrength, 1.0, shadow);
        fragColor = vec4(col, fade * 0.92);
    }
}
"""

# ---------------------------------------------------------------------------
# Physically-Based Transparent Acrylic Preview Shader (IOR = 1.49, 2-pass refraction)
# ---------------------------------------------------------------------------
ACRYLIC_VERT = """#version 330 core
layout(location = 0) in vec3 a_pos;
layout(location = 1) in vec3 a_normal;
uniform mat4 u_mvp;
uniform mat4 u_view;
out vec3 v_world_pos;
out vec3 v_world_normal;
out vec3 v_view_normal;
void main() {
    v_world_pos = a_pos;
    v_world_normal = normalize(a_normal);
    v_view_normal = normalize(mat3(u_view) * a_normal);
    gl_Position = u_mvp * vec4(a_pos, 1.0);
}
"""

ACRYLIC_FRAG = """#version 330 core
in vec3 v_world_pos;
in vec3 v_world_normal;
in vec3 v_view_normal;
out vec4 fragColor;

uniform vec3 u_cam_pos;
uniform vec2 u_resolution;
uniform float u_ior;                // Internal acrylic IOR = 1.49
uniform sampler2D u_refraction_tex;

vec3 sampleStudioEnv(vec3 R) {
    float h = clamp(R.y * 0.5 + 0.5, 0.0, 1.0);
    vec3 sky = mix(vec3(0.08, 0.11, 0.17), vec3(0.24, 0.33, 0.46), h);
    // Overhead studio softbox panels
    float box1 = smoothstep(0.60, 0.92, dot(R, normalize(vec3(0.45, 0.78, 0.35))));
    float box2 = smoothstep(0.66, 0.95, dot(R, normalize(vec3(-0.72, 0.55, -0.35))));
    float strip = smoothstep(0.84, 0.97, abs(dot(R, normalize(vec3(0.0, 0.15, 1.0))))) * smoothstep(-0.1, 0.35, R.y);
    sky += vec3(1.00, 0.98, 0.95) * box1 * 1.45;
    sky += vec3(0.68, 0.85, 1.00) * box2 * 0.95;
    sky += vec3(0.55, 0.75, 0.98) * strip * 0.25;
    return sky;
}

void main() {
    vec3 N = normalize(v_world_normal);
    vec3 V = normalize(u_cam_pos - v_world_pos);
    if (dot(N, V) < 0.0) {
        N = -N;
    }

    vec2 screenUV = gl_FragCoord.xy / max(u_resolution, vec2(1.0));
    vec3 Nv = normalize(v_view_normal);

    // Physical refraction offset weighted by acrylic IOR = 1.49
    float refrStrength = 0.068 * (u_ior - 1.0) / 0.49;
    vec2 offset = -Nv.xy * refrStrength;

    // Subtle realistic chromatic dispersion across R/G/B channels
    float disp = 0.0045;
    vec2 uvR = clamp(screenUV + offset * (1.0 - disp), 0.002, 0.998);
    vec2 uvG = clamp(screenUV + offset, 0.002, 0.998);
    vec2 uvB = clamp(screenUV + offset * (1.0 + disp), 0.002, 0.998);

    vec3 refracted = vec3(
        texture(u_refraction_tex, uvR).r,
        texture(u_refraction_tex, uvG).g,
        texture(u_refraction_tex, uvB).b
    );

    // Clear PMMA / acrylic very faint cool optical edge tint (Beer-Lambert feel)
    float ndv = clamp(dot(N, V), 0.0, 1.0);
    float edgeThickness = mix(1.0, 2.2, pow(1.0 - ndv, 2.0));
    vec3 absorption = exp(-vec3(0.055, 0.020, 0.008) * edgeThickness);
    refracted *= absorption;
    // Slight brightness lift on curved facets simulating internal light gathering
    float slopeAccent = clamp(length(Nv.xy) * 0.55, 0.0, 1.0);
    refracted += vec3(0.08, 0.14, 0.20) * slopeAccent * 0.35;

    // Schlick Fresnel reflection for air/acrylic boundary
    float f0 = pow((u_ior - 1.0) / (u_ior + 1.0), 2.0);
    float fresnel = f0 + (1.0 - f0) * pow(1.0 - ndv, 4.5);

    vec3 R = reflect(-V, N);
    vec3 envRefl = sampleStudioEnv(R);

    // Dual crisp studio specular highlights for polished manufactured acrylic
    vec3 L1 = normalize(vec3(0.55, 0.78, 0.42));
    vec3 L2 = normalize(vec3(-0.70, 0.45, -0.55));
    vec3 H1 = normalize(L1 + V);
    vec3 H2 = normalize(L2 + V);
    float spec1 = pow(max(dot(N, H1), 0.0), 190.0) * 1.45;
    float spec1Broad = pow(max(dot(N, H1), 0.0), 28.0) * 0.12;
    float spec2 = pow(max(dot(N, H2), 0.0), 120.0) * 0.55;

    // Delicate luminous rim edge so clear acrylic contour reads cleanly
    float rim = pow(1.0 - ndv, 3.0) * 0.28;
    vec3 col = mix(refracted, envRefl, clamp(fresnel * 1.15, 0.0, 0.92));
    col += vec3(1.0, 0.99, 0.97) * (spec1 + spec1Broad);
    col += vec3(0.75, 0.90, 1.0) * spec2;
    col += vec3(0.65, 0.88, 1.0) * rim;

    fragColor = vec4(clamp(col, 0.0, 1.0), 1.0);
}
"""

# ---------------------------------------------------------------------------
# Caustic Projection Screen Shader
# ---------------------------------------------------------------------------
CAUSTIC_VERT = """#version 330 core
layout(location = 0) in vec3 a_pos;
layout(location = 1) in vec2 a_uv;
uniform mat4 u_mvp;
out vec2 v_uv;
void main() {
    v_uv = a_uv;
    gl_Position = u_mvp * vec4(a_pos, 1.0);
}
"""

CAUSTIC_FRAG = """#version 330 core
in vec2 v_uv;
out vec4 fragColor;
uniform sampler2D u_caustic_tex;
void main() {
    vec3 c = texture(u_caustic_tex, v_uv).rgb;
    // Slight dark optical screen backing with crisp luminous caustic image
    vec3 screenCol = vec3(0.03, 0.035, 0.045) + c * 1.15;
    // Subtle glowing cyan bezel right at screen edge
    vec2 edge = min(v_uv, 1.0 - v_uv);
    float border = 1.0 - smoothstep(0.0, 0.012, min(edge.x, edge.y));
    screenCol = mix(screenCol, vec3(0.28, 0.72, 0.95), border * 0.75);
    fragColor = vec4(clamp(screenCol, 0.0, 1.0), 0.92);
}
"""
