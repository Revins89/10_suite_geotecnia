# ====================================================== #
#   DISTRIBUCIÓN VERTICAL Y EN PLANTA - ÁREA IRREGULAR   #
#               MÉTODO DE DAMY Y CASALES                 #
#                    Date: 22-12-2026                    #
#     Program author Ing. Cristhian Guanoluisa Erazo     #
#                      CGE v1.0 2026                     #
# ====================================================== #

# --- IMPORTACIÓN DE LIBRERÍAS ---
from timeit import default_timer  # Para medir con alta precisión el tiempo de cálculo (ms)
import numpy as np                # Para cálculo matricial vectorizado (alta velocidad en mallas)
import pandas as pd               # Para manejar la tabla dinámica de vértices (X, Y)
import plotly.graph_objects as go # Para generar gráficos interactivos (contorno y mapas de calor)
import streamlit as st            # Framework de la interfaz web

# --- CONFIGURACIÓN GENERAL DE LA PÁGINA ---
# Define el título en la pestaña del navegador y usa todo el ancho disponible ('wide')
st.set_page_config(page_title='Distribución Esfuerzos - Damy', layout='wide')

# Encabezado principal y firma (mismo formato que Módulos 1 y 2)
st.title('DISTRIBUCIÓN DE ESFUERZOS — ÁREA IRREGULAR')
st.caption('Desarrollado por Cristhian Guanoluisa Erazo, Ing., MSc. | Método de Damy y Casales (1985) | v1.0 - 2026')


# ====================================================== #
#              FUNCIONES GEOMÉTRICAS Y MOTOR             #
# ====================================================== #

def calcular_area_y_centroide(verts):
    """
    Calcula el área orientada y el centro geométrico (centroide Xc, Yc)
    de cualquier polígono usando la fórmula del cordón (Shoelace Formula).
    """
    x = verts[:, 0]                  # Vector con todas las coordenadas X
    y = verts[:, 1]                  # Vector con todas las coordenadas Y
    x_sig = np.roll(x, -1)           # Desplaza X una posición (X_i+1); el último se une con el primero
    y_sig = np.roll(y, -1)           # Desplaza Y una posición (Y_i+1); el último se une con el primero

    cruz = x * y_sig - x_sig * y     # Producto cruz de cada segmento (igual al determinante F respecto al origen)
    area_orientada = 0.5 * np.sum(cruz)  # Positiva si los vértices están en sentido antihorario

    # Evita división por cero si los vértices son colineales (área = 0)
    if abs(area_orientada) < 1e-12:
        return 0.0, float(np.mean(x)), float(np.mean(y))

    # Fórmulas exactas del centroide de un polígono cerrado
    xc = np.sum((x + x_sig) * cruz) / (6.0 * area_orientada)
    yc = np.sum((y + y_sig) * cruz) / (6.0 * area_orientada)
    return float(area_orientada), float(xc), float(yc)


def esfuerzo_damy_matriz(X_grid, Y_grid, Z_grid, verts, q, modelo='Boussinesq', mu=0.30):
    """
    Implementación vectorizada (NumPy) de las ecuaciones (11), (12), (13) y (14)
    del paper de Damy y Casales (1985).
    Acepta tanto escalares (consulta puntual) como matrices 2D completas (mapas de calor).
    """
    # Convierte entradas a arreglos float de NumPy (sirve para punto único o malla 2D)
    X_arr = np.asarray(X_grid, dtype=float)
    Y_arr = np.asarray(Y_grid, dtype=float)
    Z_arr = np.asarray(Z_grid, dtype=float)

    # En z = 0 se usa un valor infinitesimal (1e-5) para evitar indeterminación a = z/H = 0
    # y garantizar que Δσz tienda a q0 dentro del polígono y a 0 fuera de él
    Z_safe = np.where(Z_arr == 0.0, 1e-5, Z_arr)

    # Constante κ (kappa) de Westergaard en función de la relación de Poisson μ
    ka = np.sqrt((1.0 - 2.0 * mu) / (2.0 * (1.0 - mu)))

    # Matriz acumuladora donde se sumará el aporte de cada triángulo (inicia en ceros)
    suma_esfuerzos = np.zeros_like(X_arr, dtype=float)

    # Número total de vértices (n lados -> siempre se forman exactamente n triángulos)
    n = len(verts)

    # Único bucle del algoritmo: recorre cada lado del polígono (i -> i+1)
    for i in range(n):
        x1, y1 = verts[i]                # Vértice inicial V_i
        x2, y2 = verts[(i + 1) % n]      # Vértice final V_{i+1} (% n cierra automáticamente V_n con V_1)

        # Traslación de coordenadas: coloca el origen en cada punto de evaluación (X, Y)
        xp1 = x1 - X_arr
        yp1 = y1 - Y_arr
        xp2 = x2 - X_arr
        yp2 = y2 - Y_arr

        # Diferencias y longitud L del lado actual
        dx = xp2 - xp1
        dy = yp2 - yp1
        L = np.hypot(dx, dy)             # Equivale a sqrt(dx^2 + dy^2)
        if L < 1e-12:                    # Si dos vértices consecutivos son idénticos, se omite el lado
            continue

        # Doble área orientada F (producto cruz):
        # F > 0 -> sentido antihorario (suma área/esfuerzo)
        # F < 0 -> sentido horario (resta automáticamente áreas exteriores o huecos)
        F = xp1 * yp2 - xp2 * yp1

        # Máscara booleana para detectar dónde el punto NO es colineal con el lado (F != 0)
        mask = np.abs(F) > 1e-12
        # Reemplaza temporalmente F=0 por 1.0 para que NumPy no arroje advertencia de división por cero
        F_safe = np.where(mask, F, 1.0)

        # Parámetros geométricos C1 = tan(θ1) y C2 = tan(θ2)
        C1 = (xp1 * dx + yp1 * dy) / F_safe
        C2 = (xp2 * dx + yp2 * dy) / F_safe

        # Parámetro adimensional a = z / H, donde la altura perpendicular es H = |F| / L
        A = (Z_safe * L) / np.abs(F_safe)
        G = A**2 + 1.0                   # Factor auxiliar (1 + a^2) que se repite en todas las fórmulas

        # --- EVALUACIÓN SEGÚN LA TEORÍA SELECCIONADA ---
        if modelo == 'Boussinesq':
            # Ecuación (11) de Damy y Casales
            B1 = (A * C1) / np.sqrt(G + C1**2)
            B2 = (A * C2) / np.sqrt(G + C2**2)
            contrib = (q / (2.0 * np.pi)) * (
                np.arctan(C2) - np.arctan(C1)
                - np.arctan(B2) + np.arctan(B1)
                + (B2 - B1) / G
            )

        elif modelo == 'Westergaard':
            # Ecuación (12) de Damy y Casales
            ka_A2 = (ka**2) * (A**2) + 1.0
            W1 = (ka * A * C1) / np.sqrt(ka_A2 + C1**2)
            W2 = (ka * A * C2) / np.sqrt(ka_A2 + C2**2)
            contrib = (q / (2.0 * np.pi)) * (
                np.arctan(C2) - np.arctan(C1)
                - np.arctan(W2) + np.arctan(W1)
            )

        elif modelo == 'Fröhlich (χ = 2)':
            # Ecuación (13) de Damy y Casales
            sqrt_G = np.sqrt(G)
            J1 = C1 / sqrt_G
            J2 = C2 / sqrt_G
            contrib = (q / (2.0 * np.pi * sqrt_G)) * (np.arctan(J2) - np.arctan(J1))

        else:  # 'Fröhlich (χ = 4)'
            # Ecuación (14) de Damy y Casales
            sqrt_G = np.sqrt(G)
            J1 = C1 / sqrt_G
            J2 = C2 / sqrt_G
            M = (3.0 * A**2 + 2.0) / sqrt_G
            N1 = (A**2 * C1) / (G + C1**2)
            N2 = (A**2 * C2) / (G + C2**2)
            contrib = (q / (4.0 * np.pi * G)) * (
                M * (np.arctan(J2) - np.arctan(J1)) + (N2 - N1)
            )

        # Solo suma el aporte donde F != 0 (donde F == 0 aporta exactamente 0.0)
        suma_esfuerzos += np.where(mask, contrib, 0.0)

    return suma_esfuerzos


def crear_botones_vista(tick_size):
    """
    Crea la barra de botones interactivos debajo de cada gráfico Plotly
    (mismo estilo y funcionalidad que en el Módulo 2).
    """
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
                    args=[{
                        'contours': {
                            'coloring': 'heatmap',
                            'showlines': True,
                            'showlabels': True,
                            'labelfont': {'size': tick_size, 'color': 'white'},
                        },
                        'line.width': 1,
                    }],
                ),
                dict(
                    label='Mapa de Calor',
                    method='restyle',
                    args=[{
                        'contours': {
                            'coloring': 'heatmap',
                            'showlines': False,
                            'showlabels': False,
                        },
                        'line.width': 0,
                    }],
                ),
                dict(
                    label='Isóbaras',
                    method='restyle',
                    args=[{
                        'contours': {
                            'coloring': 'lines',
                            'showlines': True,
                            'showlabels': True,
                            'labelfont': {'size': tick_size, 'color': 'black'},
                        },
                        'line.width': 1,
                    }],
                ),
                dict(
                    label='Mostrar Valores',
                    method='restyle',
                    args=[{'contours.showlabels': True, 'contours.labelfont.size': tick_size}],
                ),
                dict(
                    label='Ocultar Valores',
                    method='restyle',
                    args=[{'contours.showlabels': False}],
                ),
            ],
        )
    ]


# ====================================================== #
#              PANEL LATERAL (ENTRADAS)                  #
# ====================================================== #
st.sidebar.header('Datos de Entrada')

# Valores iniciales de ejemplo (rectángulo 30x50 de tu Excel, editable libremente)
DEFAULT_VERTS = pd.DataFrame(
    [(0.0, 0.0), (30.0, 0.0), (30.0, 50.0), (0.0, 50.0)],
    columns=['X (m)', 'Y (m)']
)

with st.sidebar.expander('1. Geometría del Polígono', expanded=True):
    st.caption('Ingresa los vértices en **sentido antihorario**. El número de vértices se detecta automáticamente.')
    # Tabla dinámica: el usuario puede editar, añadir (+) o borrar filas libremente
    df_verts = st.data_editor(
        DEFAULT_VERTS,
        num_rows='dynamic',
        use_container_width="stretch",
        hide_index=False,
    )

    # Elimina filas vacías y convierte a arreglo NumPy de tamaño (n, 2)
    vertices = df_verts.dropna().to_numpy(dtype=float)

    # Validación mínima: se necesitan al menos 3 vértices para formar un polígono
    if len(vertices) < 3:
        st.error('Ingresa al menos 3 vértices válidos.')
        st.stop()

    # Calcula área orientada y centro geométrico (centroide)
    area_signed, xc, yc = calcular_area_y_centroide(vertices)

    # Si el usuario ingresó los puntos en sentido horario (área negativa),
    # los invierte internamente para que el signo de los esfuerzos sea siempre positivo
    if area_signed < 0:
        st.warning('Vértices en sentido horario detectados; se ordenarán internamente en sentido antihorario.')
        vertices = vertices[::-1]
        area_signed, xc, yc = calcular_area_y_centroide(vertices)

    # Resumen automático de la geometría validada
    st.caption(f'**Vértices:** {len(vertices)} | **Área:** {area_signed:,.2f} m²')
    st.caption(f'**Centroide:** Xc = {xc:.2f} m, Yc = {yc:.2f} m')

# Límites geométricos del polígono (para configurar profundidades y márgenes automáticos)
x_v, y_v = vertices[:, 0], vertices[:, 1]
x_min_p, x_max_p = float(np.min(x_v)), float(np.max(x_v))
y_min_p, y_max_p = float(np.min(y_v)), float(np.max(y_v))
dim_ref = max(x_max_p - x_min_p, y_max_p - y_min_p, 1.0)

with st.sidebar.expander('2. Carga, Teoría y Profundidad', expanded=True):
    q0 = st.number_input(
        'Sobrecarga uniforme q₀ (kPa)', min_value=0.0, value=100.0, step=5.0, format='%.2f'
    )
    # Selector de las 4 teorías del paper de Damy y Casales
    teoria = st.selectbox(
        'Teoría de distribución',
        ['Boussinesq', 'Westergaard', 'Fröhlich (χ = 2)', 'Fröhlich (χ = 4)'],
        index=0,
    )
    # Relación de Poisson: solo se solicita si el usuario elige Westergaard
    mu = 0.30
    if teoria == 'Westergaard':
        mu = st.number_input(
            'Relación de Poisson (μ)',
            min_value=0.0, max_value=0.499, value=0.30, step=0.05, format='%.2f'
        )

    z_max = st.number_input(
        'Profundidad máxima Zmax (m)',
        min_value=0.5, value=round(1.5 * dim_ref, 1), step=1.0, format='%.2f'
    )
    Z_eval = st.number_input(
        'Profundidad de planta Z (m)',
        min_value=0.0, max_value=float(z_max), value=round(min(0.1 * dim_ref, z_max), 2), step=0.5, format='%.2f'
    )

# Contenedor reservado para mantener la Consulta Puntual arriba de "Opciones de Gráfico"
slot_consulta = st.sidebar.container()

with st.sidebar.expander('Opciones de Gráfico', expanded=False):
    n_grid = st.select_slider(
        'Resolución de malla (nodos por eje)',
        options=[80, 120, 160, 200, 250], value=160
    )
    tick_size = st.slider('Tamaño etiquetas isóbaras', min_value=8, max_value=16, value=12, step=1)
    ejes_size = st.slider('Tamaño etiquetas ejes', min_value=8, max_value=16, value=10, step=1)
    titulos_size = st.slider('Tamaño títulos', min_value=8, max_value=16, value=12, step=1)


# ====================================================== #
#           VISTA PRELIMINAR DEL CONTORNO                #
# ====================================================== #
# Márgenes proporcionales en los 4 lados (semejante a la Fig. 2 del Módulo 1)
margen = 0.5 * dim_ref
x_lo, x_hi = x_min_p - margen, x_max_p + margen
y_lo, y_hi = y_min_p - margen, y_max_p + margen

# Arreglos cerrados (repiten el primer punto al final) para dibujar el polígono
x_poly = np.append(x_v, x_v[0])
y_poly = np.append(y_v, y_v[0])

with st.expander('Vista Preliminar del Polígono (verifica la forma antes de calcular)', expanded=True):
    col_prev, col_ctrl = st.columns([3, 1])

    with col_prev:
        fig_prev = go.Figure()
        # Contorno sombreado del polígono
        fig_prev.add_trace(go.Scatter(
            x=x_poly, y=y_poly,
            mode='lines+markers+text',
            fill='toself',
            fillcolor='rgba(30, 136, 229, 0.15)',
            line=dict(color='#1565c0', width=2.5),
            marker=dict(color='#0d47a1', size=8),
            text=[f'V{i+1}' for i in range(len(vertices))] + [''],
            textposition='top center',
            name='Polígono',
        ))
        # Punto rojo indicando el centro geométrico (por donde pasará el corte X–Z)
        fig_prev.add_trace(go.Scatter(
            x=[xc], y=[yc],
            mode='markers+text',
            marker=dict(color='#d32f2f', size=9, symbol='x'),
            text=[f'  Centroide ({xc:.2f}, {yc:.2f})'],
            textposition='middle right',
            name='Centroide',
        ))
        # Línea punteada mostrando el eje de corte vertical en Y = Yc
        fig_prev.add_shape(
            type='line', x0=x_lo, x1=x_hi, y0=yc, y1=yc,
            line=dict(color='#d32f2f', width=1.5, dash='dash'),
        )
        fig_prev.update_xaxes(
            title='X (m)', range=[x_lo, x_hi], showgrid=True, mirror=True,
            showline=True, linecolor='black', ticks='outside'
        )
        fig_prev.update_yaxes(
            title='Y (m)', range=[y_lo, y_hi], scaleanchor='x', scaleratio=1,
            showgrid=True, mirror=True, showline=True, linecolor='black', ticks='outside'
        )
        fig_prev.update_layout(height=300, margin=dict(t=20, b=35, l=50, r=20), showlegend=False)
        st.plotly_chart(fig_prev, use_container_width="stretch")

    with col_ctrl:
        st.info('Cuando el contorno y el sentido de los vértices sean correctos, presiona **CALCULAR**.')
        # Botón para confirmar y guardar el cálculo en el estado de sesión
        if st.button('CALCULAR', type='primary', use_container_width="stretch"):
            st.session_state['calculado_mod3'] = True


# ====================================================== #
#           CÁLCULO MATRICIAL Y RESULTADOS               #
# ====================================================== #
# Ejecuta el cálculo pesado solo después de confirmar en el botón CALCULAR
if st.session_state.get('calculado_mod3', False):
    t0 = default_timer()  # Inicio del cronómetro

    # Vectores unidimensionales de coordenadas
    x_vec = np.linspace(x_lo, x_hi, n_grid)
    y_vec = np.linspace(y_lo, y_hi, n_grid)
    z_vec = np.linspace(0.0, z_max, n_grid)

    # Cuadrícula 1: Corte Vertical (X, Z) pasando exactamente por Y = yc (centroide)
    Xv, Zv = np.meshgrid(x_vec, z_vec)
    Yv_const = np.full_like(Xv, yc)
    SV = esfuerzo_damy_matriz(Xv, Yv_const, Zv, vertices, q0, teoria, mu)

    # Cuadrícula 2: Vista en Planta (X, Y) a profundidad constante Z = Z_eval
    Xp, Yp = np.meshgrid(x_vec, y_vec)
    Zp_const = np.full_like(Xp, Z_eval)
    SP = esfuerzo_damy_matriz(Xp, Yp, Zp_const, vertices, q0, teoria, mu)

    # Esfuerzo en el centroide a profundidad Z_eval (para tarjeta KPI)
    ds_centroide_z = float(esfuerzo_damy_matriz(xc, yc, Z_eval, vertices, q0, teoria, mu))

    t1 = default_timer()  # Fin del cronómetro

    # --- CONSULTA PUNTUAL EN EL PANEL LATERAL ---
    with slot_consulta.expander('Consulta Puntual (Δσz)', expanded=False):
        x_pt = st.number_input(
            'Coordenada X (m)', min_value=float(x_lo), max_value=float(x_hi),
            value=float(round(xc, 2)), step=0.5, format='%.2f'
        )
        y_pt = st.number_input(
            'Coordenada Y (m)', min_value=float(y_lo), max_value=float(y_hi),
            value=float(round(yc, 2)), step=0.5, format='%.2f'
        )
        ds_pt = float(esfuerzo_damy_matriz(x_pt, y_pt, Z_eval, vertices, q0, teoria, mu))
        st.metric(
            label=f'Δσz en ({x_pt:.2f}, {y_pt:.2f}) a Z = {Z_eval:.2f} m',
            value=f'{ds_pt:.3f} kPa',
            icon=':material/my_location:',
            border=True,
        )

    # --- 4 TARJETAS KPI EN LA PARTE SUPERIOR ---
    col1, col2, col3, col4 = st.columns(4)
    col1.metric('q₀ (Esfuerzo de contacto)', f'{q0:,.2f} kPa', icon=':material/vertical_align_bottom:', border=True)
    col2.metric(f'Δσz centroide (Z={Z_eval:.2f} m)', f'{ds_centroide_z:.3f} kPa', icon=':material/center_focus_strong:', border=True)
    col3.metric('Nodos evaluados', f'{SV.size + SP.size:,}', icon=':material/lens_blur:', border=True)
    col4.metric('Tiempo de cálculo', f'{(t1 - t0) * 1000:.1f} ms', icon=':material/acute:', border=True)

    # --- VISUALIZACIÓN EN DOS COLUMNAS (IGUAL QUE MÓDULO 1) ---
    col_izq, col_der = st.columns(2)

    # --- GRÁFICO 1 (IZQUIERDA): CORTE VERTICAL X-Z POR EL CENTROIDE ---
    with col_izq:
        st.markdown(
            f"<h4 style='font-size: 16px; margin-bottom: 0;'>Fig 1. Corte Vertical (Eje X–X por centroide Yc = {yc:.2f} m) — {teoria}</h4>",
            unsafe_allow_html=True,
        )
        fig_v = go.Figure()
        fig_v.add_trace(go.Contour(
            z=SV, x=x_vec, y=z_vec,
            colorscale='Jet', zmin=0, zmax=q0,
            colorbar=dict(
                title=dict(text='Δσz<br>(kPa)', font=dict(size=titulos_size, color='black')),
                tickfont=dict(size=ejes_size, color='black'), ticks='outside',
            ),
            contours=dict(
                coloring='heatmap', showlines=True, showlabels=True,
                labelfont=dict(size=tick_size, color='white'),
            ),
            line=dict(color='rgba(255,255,255,1)', width=1),
            hovertemplate='Dist. X : %{x:.2f} m<br>Prof. Z : %{y:.2f} m<br>Δσz : %{z:.3f} kPa<extra></extra>',
            name='Corte Vertical',
        ))
        # Línea horizontal marcando la profundidad Z de análisis
        fig_v.add_shape(
            type='line', x0=x_lo, x1=x_hi, y0=Z_eval, y1=Z_eval,
            line=dict(color='black', width=2.5, dash='solid'),
        )
        fig_v.add_annotation(
            x=x_hi * 0.98, y=Z_eval, text=f' Z = {Z_eval:.2f} m ',
            showarrow=False, yshift=10, xanchor='right',
            font=dict(color='black', size=11), bgcolor='rgba(250,250,250,1)',
        )
        fig_v.update_xaxes(
            side='top', title=dict(text='Distancia X (m)', font=dict(size=titulos_size, color='black')),
            range=[x_lo, x_hi], constrain='domain', ticks='outside', minor_ticks='outside',
            tickcolor='black', tickfont=dict(size=ejes_size, color='black'),
            zeroline=False, showline=True, linewidth=1.0, linecolor='black', mirror=True,
        )
        fig_v.update_yaxes(
            title=dict(text='Profundidad Z (m)', font=dict(size=titulos_size, color='black')),
            scaleanchor='x', scaleratio=1, constrain='domain', autorange='reversed',
            ticks='outside', minor_ticks='outside', tickcolor='black',
            tickfont=dict(size=ejes_size, color='black'),
            zeroline=False, showline=True, linewidth=1.0, linecolor='black', mirror=True,
        )
        fig_v.update_layout(
            showlegend=False, height=560, margin=dict(t=55, b=80, l=60, r=20),
            updatemenus=crear_botones_vista(tick_size),
        )
        st.plotly_chart(
            fig_v, use_container_width="stretch",
            config={'toImageButtonOptions': {'format': 'png', 'filename': f'corte_damy_Z_{Z_eval:.2f}m', 'scale': 2}},
        )

    # --- GRÁFICO 2 (DERECHA): VISTA EN PLANTA X-Y ---
    with col_der:
        st.markdown(
            f"<h4 style='font-size: 16px; margin-bottom: 0;'>Fig 2. Vista en Planta a Z = {Z_eval:.2f} m</h4>",
            unsafe_allow_html=True,
        )
        fig_p = go.Figure()
        fig_p.add_trace(go.Contour(
            z=SP, x=x_vec, y=y_vec,
            colorscale='Jet', zmin=0, zmax=q0,
            colorbar=dict(
                title=dict(text='Δσz<br>(kPa)', font=dict(size=titulos_size, color='black')),
                tickfont=dict(size=ejes_size, color='black'), ticks='outside',
            ),
            contours=dict(
                coloring='heatmap', showlines=True, showlabels=True,
                labelfont=dict(size=tick_size, color='white'),
            ),
            line=dict(color='rgba(255,255,255,1)', width=1),
            hovertemplate='Dist. X: %{x:.2f} m<br>Dist. Y: %{y:.2f} m<br>Δσz : %{z:.3f} kPa<extra></extra>',
            name='Vista en Planta',
        ))
        # Dibuja el contorno exacto del polígono sobre el mapa de calor
        fig_p.add_trace(go.Scatter(
            x=x_poly, y=y_poly, mode='lines+markers',
            line=dict(color='black', width=2.5),
            marker=dict(color='black', size=5),
            hoverinfo='skip', name='Polígono',
        ))
        # Línea punteada mostrando por dónde pasa el corte vertical (Y = Yc)
        fig_p.add_shape(
            type='line', x0=x_lo, x1=x_hi, y0=yc, y1=yc,
            line=dict(color='black', width=1.8, dash='dash'),
        )
        fig_p.add_annotation(
            x=x_hi * 0.98, y=yc, text=f' Corte Yc = {yc:.2f} m ',
            showarrow=False, yshift=10, xanchor='right',
            font=dict(color='black', size=10), bgcolor='rgba(250,250,250,0.9)',
        )
        fig_p.update_xaxes(
            side='top', title=dict(text='Distancia X (m)', font=dict(size=titulos_size, color='black')),
            range=[x_lo, x_hi], constrain='domain', ticks='outside', minor_ticks='outside',
            tickcolor='black', tickfont=dict(size=ejes_size, color='black'),
            zeroline=False, showline=True, linewidth=1.0, linecolor='black', mirror=True,
        )
        fig_p.update_yaxes(
            title=dict(text='Distancia Y (m)', font=dict(size=titulos_size, color='black')),
            scaleanchor='x', scaleratio=1, constrain='domain', ticks='outside', minor_ticks='outside',
            tickcolor='black', tickfont=dict(size=ejes_size, color='black'),
            zeroline=False, showline=True, linewidth=1.0, linecolor='black', mirror=True,
        )
        fig_p.update_layout(
            showlegend=False, height=560, margin=dict(t=55, b=80, l=60, r=20),
            updatemenus=crear_botones_vista(tick_size),
        )
        st.plotly_chart(
            fig_p, use_container_width="stretch",
            config={'toImageButtonOptions': {'format': 'png', 'filename': f'planta_damy_Z_{Z_eval:.2f}m', 'scale': 2}},
        )