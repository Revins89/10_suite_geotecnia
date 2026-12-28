# © 2026 Cristhian Guanoluisa Erazo — CGE-Suite. Todos los derechos reservados.
# ====================================================== #
#    DISTRIBUCIÓN VERTICAL Y EN PLANTA - UN PLINTO       #
#                    Date: 19-12-2026                    #
#     Program author Ing. Cristhian Guanoluisa Erazo     #
#                      CGE v1.0 2026                     #
# ====================================================== #
from timeit import default_timer
import numpy as np
import plotly.graph_objects as go
import streamlit as st

# Configuración de la página
st.set_page_config(page_title='Distribución Esfuerzos', layout='wide')

st.title('DISTRIBUCIÓN DE ESFUERZOS')
st.caption(
    'Integración analítica para áreas regulares:  \n'
    'Modelo constitutivo: **Boussinesq (1885)**'
)

# _________ PANEL LATERAL (ENTRADAS) _________
st.sidebar.header('Datos de Entrada')

with st.sidebar.expander('Geometría y Carga', expanded=False):
    P = st.number_input(
        'Carga P (kN)', min_value=0.0, value=80.0, step=5.0, format='%.1f',
    )
    B = st.number_input(
        'Ancho B — eje X (m)', min_value=0.1, value=2.0, step=0.1, format='%.2f'
    )
    L = st.number_input(
        'Largo L — eje Y (m)', min_value=0.1, value=2.0, step=0.1, format='%.2f'
    )
    z_max = st.number_input(
        'Profundidad máxima (m)', min_value=B, value=3*B, step=0.1, format='%.2f'
        )
    Z_eval = st.number_input(
        'Profundidad de análisis Z (m)', min_value=0.001, max_value=float(z_max),
        value=B/2, step=0.1, format='%.2f',
    )

# Espacio reservado para Consulta Puntual (mantiene el orden visual en el sidebar)
slot_consulta = st.sidebar.container()

with st.sidebar.expander('Opciones de Gráfico', expanded=False):
    esc = st.select_slider(
        'Resolución de cuadrícula (m)', options=[0.01, 0.02, 0.05, 0.1, 0.2], value=0.02
    )
    tick_size = st.slider(
        'Tamaño etiquetas isóbaras', min_value=8, max_value=16, value=12, step=1
    )
    ejes_size = st.slider(
        'Tamaño etiquetas ejes', min_value=8, max_value=16, value=10, step=1
    )
    titulos_size = st.slider(
        'Tamaño títulos', min_value=8, max_value=16, value=12, step=1
    )

# Esfuerzo transmitido al suelo (kPa)
q0 = P / (B * L)

# _________ DOMINIO DE ANÁLISIS (SIMETRÍA EN X = 0) _________
t0 = default_timer()

# Mismo ancho X para ambos gráficos (mirror completo del bulbo)
x_lim = round(1.5 * B, 1)
y_lim = round(max(1.5 * L / 2.0, x_lim), 1)

x_vec = np.arange(-x_lim, x_lim + esc, esc)
z_vec = np.arange(0.0, z_max + esc, esc)
y_vec = np.arange(-y_lim, y_lim + esc, esc)

# Cuadrícula para Corte Vertical (X, Z)
Xv, Zv = np.meshgrid(x_vec, z_vec)
Zv_calc = np.where(Zv == 0, 1e-5, Zv)  # Evita división por cero en z = 0

# Cuadrícula para Vista en Planta (X, Y)
Xp, Yp = np.meshgrid(x_vec, y_vec)


# _________ FUNCIÓN VECTORIZADA DE BOUSSINESQ / FADUM _________
def factor_influencia_esquina(m, n):
    F = m**2 + n**2 + 1.0
    G = (m**2) * (n**2)
    H = 2.0 * m * n * np.sqrt(F)
    termino_atan = np.arctan2(H, F - G)
    I = (H / (F + G)) * ((F + 1.0) / F) + termino_atan
    return I / (4.0 * np.pi)


def esfuerzo_vertical_xz(X_grid, Z_grid, B_p, L_p, q):
    """Calcula Δσz(X, Z) en el eje central (Y = 0) con simetría respecto a X = 0."""
    dx = np.abs(X_grid)
    n = (L_p / 2.0) / Z_grid

    c1 = dx + (B_p / 2.0)
    Io1 = factor_influencia_esquina(c1 / Z_grid, n)

    c2 = dx - (B_p / 2.0)
    Io2 = factor_influencia_esquina(np.abs(c2) / Z_grid, n)

    Io_total = 2.0 * (Io1 - np.sign(c2) * Io2)
    return Io_total * q


def esfuerzo_planta_xy(X_grid, Y_grid, Z_val, B_p, L_p, q):
    """Calcula Δσz(X, Y) a una profundidad constante Z con origen en el centro del plinto."""
    dx = np.abs(X_grid)
    dy = np.abs(Y_grid)

    cx1 = dx + (B_p / 2.0)
    cx2 = dx - (B_p / 2.0)
    cy1 = dy + (L_p / 2.0)
    cy2 = dy - (L_p / 2.0)

    sx2 = np.sign(cx2)
    sy2 = np.sign(cy2)

    I1 = factor_influencia_esquina(cx1 / Z_val, cy1 / Z_val)
    I2 = factor_influencia_esquina(np.abs(cx2) / Z_val, cy1 / Z_val)
    I3 = factor_influencia_esquina(cx1 / Z_val, np.abs(cy2) / Z_val)
    I4 = factor_influencia_esquina(np.abs(cx2) / Z_val, np.abs(cy2) / Z_val)

    I_total = I1 - sx2 * I2 - sy2 * I3 + sx2 * sy2 * I4
    return I_total * q


# _________ CÁLCULO MATRICIAL _________
SV = esfuerzo_vertical_xz(Xv, Zv_calc, B, L, q0)
SP = esfuerzo_planta_xy(Xp, Yp, Z_eval, B, L, q0)

ds_centro_z = float(esfuerzo_planta_xy(np.array(0.0), np.array(0.0), Z_eval, B, L, q0))

t1 = default_timer()

# _________ CONSULTA PUNTUAL EN EL PANEL LATERAL _________
with slot_consulta.container():
    with st.expander('Consulta Puntual (Δσz)', expanded=False):
        x_pt = st.number_input(
            'Distancia X (m)', min_value=float(-x_lim), max_value=float(x_lim), value=0.0, step=float(esc), format='%.2f',
        )
        y_pt = st.number_input(
            'Distancia Y (m)', min_value=float(-y_lim), max_value=float(y_lim), value=0.0, step=float(esc), format='%.2f',
        )
        ds_pt = float(
            esfuerzo_planta_xy(np.array(x_pt), np.array(y_pt), Z_eval, B, L, q0)
        )
        st.metric(
            label=f'Δσz en (X, Y) a Z = {Z_eval:.2f} m', value=f'{ds_pt:.3f} kPa', icon=":material/my_location:", border=True,
        )

# _________ MÉTRICAS RÁPIDAS EN PANTALLA _________
col1, col2, col3, col4 = st.columns(4)
col1.metric('q₀ (Esfuerzo de contacto)', f'{q0:,.2f} kPa', icon=':material/vertical_align_bottom:', border=True,)
col2.metric(f'Δσz centro (Z={Z_eval:.2f} m)', f'{ds_centro_z:.3f} kPa', icon=':material/center_focus_strong:', border=True,)
col3.metric('Nodos evaluados', f'{SV.size + SP.size:,}', icon=':material/lens_blur:', border=True,)
col4.metric('Tiempo de cálculo', f'{(t1 - t0) * 1000:.1f} ms', icon=':material/acute:', border=True,)

# _________ FUNCIÓN PARA BOTONES DE INTERACCIÓN _________
def crear_botones_vista():
    return [
        dict(
            type='buttons',
            direction='right',
            x=0.5,
            xanchor='center',
            y=-0.12,
            showactive=True,
            active=0,
            bgcolor='#b0c4de',
            borderwidth=1,
            font=dict(color='black', size=11),
            buttons=[
                dict(
                    label='Mapa + Isóbaras',
                    method='restyle',
                    args=[
                        {
                            'contours': {
                                'coloring': 'heatmap',
                                'showlines': True,
                                'showlabels': True,
                                'labelfont': {'size': tick_size, 'color': 'white'},
                            },
                            'line.width': 1,
                        }
                    ],
                ),
                dict(
                    label='Mapa',
                    method='restyle',
                    args=[
                        {
                            'contours': {
                                'coloring': 'heatmap',
                                'showlines': False,
                                'showlabels': False,
                            },
                            'line.width': 0,
                        }
                    ],
                ),
                dict(
                    label='Isóbaras',
                    method='restyle',
                    args=[
                        {
                            'contours': {
                                'coloring': 'lines',
                                'showlines': True,
                                'showlabels': True,
                                'labelfont': {'size': tick_size, 'color': 'black'},
                            },
                            'line.width': 1,
                        }
                    ],
                ),
            ],
        )
    ]


# _________ VISUALIZACIÓN EN DOS COLUMNAS _________
col_izq, col_der = st.columns(2)

# --- GRÁFICO 1 (IZQUIERDA): CORTE VERTICAL X-Z ---
with col_izq:
    st.markdown(
                f"<h4 style='font-size: 16px; margin-bottom: 0;'>Fig 1. Corte Vertical (Eje X–X por el centro)</h4>",
                unsafe_allow_html=True,
    )
    fig_v = go.Figure()
    fig_v.add_trace(
        go.Contour(
            z=SV,
            x=x_vec,
            y=z_vec,
            colorscale='Jet',
            zmin=0,
            zmax=q0,
            colorbar=dict(
                title=dict(
                    text='Δσz<br>(kPa)', font=dict(size=titulos_size, color='black')),
                tickfont=dict(size=ejes_size, color='black'),
                ticks='outside',
            ),
            contours=dict(
                coloring='heatmap',
                showlines=True,
                showlabels=True,
                labelfont=dict(size=tick_size, color='white'),
            ),
            line=dict(color='rgba(255,255,255,1)', width=1),
            hovertemplate='Dist. X : %{x:.2f} m<br>Prof. Z : %{y:.2f} m<br>Δσz : %{z:.3f} kPa<extra></extra>',
            name='Corte Vertical',
        )
    )

    # Línea horizontal de referencia indicando la profundidad Z seleccionada
    fig_v.add_shape(
        type='line',
        x0=-x_lim,
        x1=x_lim,
        y0=Z_eval,
        y1=Z_eval,
        line=dict(color='white', width=2.5, dash='solid'), #styles: ['solid', 'dot', 'dash', 'longdash', 'dashdot', 'longdashdot']
    )
    fig_v.add_annotation(
        x=x_lim * 0.98,
        y=Z_eval,
        text=f' Z = {Z_eval:.2f} m ',
        showarrow=False,
        yshift=10,
        xanchor='right',
        font=dict(color='black', size=11),
        bgcolor='rgba(250,250,250,1)',
    )

    fig_v.update_xaxes(
        side='top',
        title=dict(text='Distancia X (m)', font=dict(size=titulos_size, color='black')),
        range=[-x_lim, x_lim],
        constrain='domain',
        ticks='outside',
        minor_ticks='outside',
        tickcolor='black',
        dtick=1,
        tickfont=dict(size=ejes_size, color='black'),
        zeroline=False,
        showline=True,
        linewidth=1.0,
        linecolor='black',
        mirror=True,
    )
    fig_v.update_yaxes(
        title=dict(text='Profundidad Z (m)', font=dict(size=titulos_size, color='black')),
        scaleanchor='x',
        scaleratio=1,
        constrain='domain',
        autorange='reversed',
        ticks='outside',
        minor_ticks='outside',
        tickcolor='black',
        dtick=1,
        tickfont=dict(size=ejes_size, color='black'),
        zeroline=False,
        showline=True,
        linewidth=1.0,
        linecolor='black',
        mirror=True,
    )
    fig_v.update_layout(
        showlegend=False,
        height=560,
        margin=dict(t=55, b=80, l=60, r=20),
        updatemenus=crear_botones_vista(),
    )
    st.plotly_chart(
        fig_v,
        width="stretch",
        config={
            'toImageButtonOptions': {
                'format': 'png',
                'filename': f'corte_vertical_Z_{Z_eval:.2f}m',
                'scale': 2,
            }
        },
    )

# --- GRÁFICO 2 (DERECHA): VISTA EN PLANTA X-Y ---
with col_der:
    st.markdown(
        f"<h4 style='font-size: 16px; margin-bottom: 0;'>Fig 2. Vista en Planta a Z = {Z_eval:.2f} m</h4>",
        unsafe_allow_html=True,
    )
    fig_p = go.Figure()
    fig_p.add_trace(
        go.Contour(
            z=SP,
            x=x_vec,
            y=y_vec,
            colorscale='Jet',
            zmin=0,
            zmax=q0,
            colorbar=dict(
                title=dict(
                    text='Δσz<br>(kPa)', font=dict(size=titulos_size, color='black')
                ),
                tickfont=dict(size=ejes_size, color='black'),
                ticks='outside',
            ),
            contours=dict(
                coloring='heatmap',
                showlines=True,
                showlabels=True,
                labelfont=dict(size=tick_size, color='white'),
            ),
            line=dict(color='rgba(255,255,255,1)', width=1),
            hovertemplate='Dist. X: %{x:.2f} m<br>Dist. Y: %{y:.2f} m<br>Δσz : %{z:.3f} kPa<extra></extra>',
            name='Vista en Planta',
        )
    )

    # Coordenadas de los 4 vértices del rectángulo (repitiendo el primero para cerrar)
    x_poly = [-B / 2.0, B / 2.0, B / 2.0, -B / 2.0, -B / 2.0]
    y_poly = [-L / 2.0, -L / 2.0, L / 2.0, L / 2.0, -L / 2.0]

    # Dibuja el contorno exacto del plinto sobre el mapa de calor
    fig_p.add_trace(
        go.Scatter(
            x=x_poly, y=y_poly, mode='lines+markers',
            line=dict(color='black', width=2.5),
            marker=dict(color='#ffffff', size=5),
            hoverinfo='skip', name='Plinto B×L',
        )
    )

    fig_p.add_annotation(
        x=0,
        y=(L / 2.0),
        text=f' {B:.2f} × {L:.2f} m ',
        showarrow=False,
        yshift=10,
        font=dict(color='black', size=11),
        bgcolor='rgba(250,250,250,1)',
    )

    fig_p.update_xaxes(
        side='top',
        title=dict(text='Distancia X (m)', font=dict(size=titulos_size, color='black')),
        range=[-x_lim, x_lim],
        constrain='domain',
        ticks='outside',
        minor_ticks='outside',
        tickcolor='black',
        dtick=1,
        tickfont=dict(size=ejes_size, color='black'),
        zeroline=False,
        showline=True,
        linewidth=1.0,
        linecolor='black',
        mirror=True,
    )
    fig_p.update_yaxes(
        title=dict(text='Distancia Y (m)', font=dict(size=titulos_size, color='black')),
        scaleanchor='x',
        scaleratio=1,
        constrain='domain',
        ticks='outside',
        minor_ticks='outside',
        tickcolor='black',
        dtick=1,
        tickfont=dict(size=ejes_size, color='black'),
        zeroline=False,
        showline=True,
        linewidth=1.0,
        linecolor='black',
        mirror=True,
    )
    fig_p.update_layout(
        showlegend=False,
        height=560,
        margin=dict(t=55, b=80, l=60, r=20),
        updatemenus=crear_botones_vista(),
    )
    st.plotly_chart(
        fig_p,
        width="stretch",
        config={
            'toImageButtonOptions': {
                'format': 'png',
                'filename': f'planta_Z_{Z_eval:.2f}m',
                'scale': 2,
            }
        },
    )