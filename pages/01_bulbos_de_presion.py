# ====================================================== #
#          SUPERPOSICIÓN ESFUERZOS - DOS PLINTOS         #
#                    Date: 15-12-2026                    #
#     Program author Ing. Cristhian Guanoluisa Erazo     #
#                      CGE v2.0 2026                     #
# ====================================================== #
from timeit import default_timer
import numpy as np
import plotly.graph_objects as go
import streamlit as st

# Configuracion de la pagina
st.set_page_config(page_title='Bulbos de Presión', layout='wide')

st.title('INCREMENTO DE ESFUERZOS — SUPERPOSICIÓN BULBOS DE PRESIÓN')
st.caption('Program author Cristhian Guanoluisa Erazo, Eng., MSc. | CGE v2.0 2026')

# _________ PANEL LATERAL (ENTRADAS) _________
st.sidebar.header('Datos de Entrada')

L = st.sidebar.number_input(
    'Separación entre ejes — L (m)', min_value=0.1, value=3.5, step=0.1, format='%.2f',
    )

with st.sidebar.expander('Plinto 1 (Izquierda)', expanded=True):
    P1 = st.number_input(
        'Carga P1 (kN)', min_value=0.0, value=80.0, step=5.0, format='%.1f'
    )
    B1 = st.number_input(
        'Ancho B1 (m)', min_value=0.1, value=2.0, step=0.1, format='%.2f'
    )
    L1 = st.number_input(
        'Largo L1 (m)', min_value=0.1, value=2.0, step=0.1, format='%.2f'
    )

with st.sidebar.expander('Plinto 2 (Derecha)', expanded=True):
    P2 = st.number_input(
        'Carga P2 (kN)', min_value=0.0, value=80.0, step=5.0, format='%.1f'
        )
    B2 = st.number_input(
        'Ancho B2 (m)', min_value=0.1, value=2.0, step=0.1, format='%.2f'
        )
    L2 = st.number_input(
        'Largo L2 (m)', min_value=0.1, value=2.0, step=0.1, format='%.2f'
        )

with st.sidebar.expander('Opciones de Gráfico', expanded=False):
    esc = st.select_slider(
        'Resolución de malla (m)', options=[0.01, 0.02, 0.05, 0.1], value=0.02
        )
    tick_size = st.slider(
        'Tamaño etiquetas isóbaras', min_value=8, max_value=16, value=12, step=1
        )
    ejes_size = st.slider(
        'Tamaño etiquetas ejes', min_value=8, max_value=16, value=10, step=1
        )
    titulos_size = st.slider(
        'Tamaño titulos', min_value=8, max_value=16, value=12, step=1
        )

# Esfuerzos transmitidos al suelo (kPa)
q1 = P1 / (B1 * L1)
q2 = P2 / (B2 * L2)

# _________ DOMINIO DE ANÁLISIS _________
t0 = default_timer()

margen = max(B1, B2) * 1.0  # Margen lateral para ver bulbos completos
x_min = -margen
x_max = L + margen
z_max = round(1.5 * max(B1, B2) + 1.01)

x_vec = np.arange(x_min, x_max + esc, esc)
z_vec = np.arange(0.0, z_max + esc, esc)

# Creamos la cuadrícula 2D (X: abscisas, Z: profundidades)
X, Z = np.meshgrid(x_vec, z_vec)
Z_calc = np.where(Z == 0, 1e-5, Z)  # Evita división por cero en superficie (z=0)


# _________ FUNCIÓN VECTORIZADA DE BOUSSINESQ / FADUM _________
def factor_influencia_esquina(m, n):
    # Calcula el factor de influencia I_o bajo la esquina de un área cargada.
    F = m**2 + n**2 + 1.0
    G = (m**2) * (n**2)
    H = 2.0 * m * n * np.sqrt(F)

    # np.arctan2 maneja correctamente el cambio de cuadrante cuando G > F
    termino_atan = np.arctan2(H, F - G)
    I = (H / (F + G)) * ((F + 1.0) / F) + termino_atan
    return I / (4.0 * np.pi)


def esfuerzo_plinto(X_grid, Z_grid, x_centro, B, L_plinto, q):
    # Calcula la matriz de esfuerzos verticales para un plinto en cualquier posición.
    dx = np.abs(X_grid - x_centro)
    n = (L_plinto / 2.0) / Z_grid

    # Sub-rectángulo 1 (hasta el borde lejano)
    c1 = dx + (B / 2.0)
    Io1 = factor_influencia_esquina(c1 / Z_grid, n)

    # Sub-rectángulo 2 (hasta el borde cercano; negativo si está bajo el plinto)
    c2 = dx - (B / 2.0)
    Io2 = factor_influencia_esquina(np.abs(c2) / Z_grid, n)

    # Factor total (multiplicado por 2 por simetría en el eje Y)
    Io_total = 2.0 * (Io1 - np.sign(c2) * Io2)
    return Io_total * q


# _________ CÁLCULO Y SUPERPOSICIÓN _________
S1 = esfuerzo_plinto(X, Z_calc, x_centro=0.0, B=B1, L_plinto=L1, q=q1)
S2 = esfuerzo_plinto(X, Z_calc, x_centro=L, B=B2, L_plinto=L2, q=q2)

# Superposición directa de matrices NumPy
R = S1 + S2

t1 = default_timer()

# _________ MÉTRICAS RÁPIDAS EN PANTALLA _________
col1, col2, col3, col4 = st.columns(4)
col1.metric('q₁ (Plinto 1)', f'{q1:.2f} kPa',icon=":material/vertical_align_bottom:", border=True)
col2.metric('q₂ (Plinto 2)', f'{q2:.2f} kPa',icon=":material/vertical_align_bottom:", border=True)
col3.metric('Nodos analizados', f'{X.size:,}',icon=":material/lens_blur:", border=True)
col4.metric('Tiempo de cálculo', f'{(t1 - t0) * 1000:.1f} ms',icon=":material/acute:", border=True)

# _________ VISUALIZACIÓN INTERACTIVA (PLOTLY) _________
fig = go.Figure()

# 1. Bulbos de presión (Mapa de calor + isóbaras)
fig.add_trace(
    go.Contour(
        z=R,
        x=x_vec,
        y=z_vec,
        colorscale='Jet',
        colorbar=dict(
                    title=dict(text='Δσz<br>(kPa)',font=dict(size=titulos_size, color='black')),
                    tickfont = dict(size = ejes_size, color='black'),
                    ticks = 'outside'
                    ),
        contours=dict(
            coloring='heatmap',
            showlines=True,
            showlabels=True,
            labelfont=dict(size=tick_size, color='white'),
                    ),
        line=dict(color='rgba(255,255,255,1)', width=1),
        hovertemplate='Dist. : %{x:.2f} m<br>Prof. : %{y:.2f} m<br>Δσz  : %{z:.3f} kPa<extra></extra>',
        name='Bulbos de esfuerzo',
    )
)

fig.update_xaxes(
    side='top',
    title=dict(text='Distancia H (m)', font=dict(size=titulos_size, color='black')),
    constrain='domain',
    ticks='outside',
    minor_ticks = 'outside',
    tickcolor='black',
    tickfont=dict(size=ejes_size, color='black'),  # Tamaño y color de los números (aquí sí va dict)
    zeroline=False,
    # --- Borde superior e inferior ---
    showline=True,
    linewidth=1.0,
    linecolor='black',
    mirror=True,
)

fig.update_yaxes(
    title=dict(text='Profundidad Z (m)', font=dict(size=titulos_size, color='black')),
    scaleanchor='x',
    scaleratio=1,
    constrain='domain',
    autorange='reversed',  # Mantiene el 0 arriba y los valores positivos hacia abajo
    ticks='outside',
    tickcolor='black',
    dtick=1,
    minor_ticks = 'outside',
    tickfont=dict(size=ejes_size, color='black'),  # Tamaño y color de los números (aquí sí va dict)
    zeroline=False,
    # --- Borde izquierdo y derecho ---
    showline=True,
    linewidth=1.0,
    linecolor='black',
    mirror=True,
)

fig.update_layout(
    #template='plotly_white',
    showlegend=False,
    height=650,
    margin=dict(t=60, b=85, l=65, r=40),
    updatemenus=[
        dict(
            type='buttons',
            direction='right',
            x=0.5,
            xanchor='center',
            y=-0.10,
            showactive=True,
            active=0,               # Indica que el botón 0 ("Mapa + Isóbaras") inicia activo
            bgcolor='#b0c4de',      # Azul acero claro (al activarse pasa a un azul oscuro bien visible)
            #bordercolor='black',
            borderwidth=1,
            font=dict(color='black', size=12),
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
                    label='Mapa de Calor',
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
                dict(
                    label='Mostrar Valores',
                    method='restyle',
                    args=[{'contours.showlabels': True,
                           'contours.labelfont.size': tick_size,}],
                ),
                dict(
                    label='Ocultar Valores',
                    method='restyle',
                    args=[{'contours.showlabels': False}],
                ),
            ],
        )
    ],
)

config = {
    'toImageButtonOptions': {
        'format': 'png',
        'filename': 'bulbos_presion_superposicion',
        'scale': 2,
    }
}

st.plotly_chart(fig, use_container_width=True, config=config)