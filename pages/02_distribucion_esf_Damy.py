# © 2026 Cristhian Guanoluisa Erazo — CGE-Suite. Todos los derechos reservados.
# ====================================================== #
#   DISTRIBUCIÓN VERTICAL Y EN PLANTA - ÁREA IRREGULAR   #
#               MÉTODO DE DAMY Y CASALES                 #
#                    Date: 22-12-2026                    #
#     Program author Ing. Cristhian Guanoluisa Erazo     #
#                      CGE v1.0 2026                     #
# ====================================================== #

from timeit import default_timer  # Para medir con alta precisión el tiempo de cálculo (ms)
import numpy as np                # Para cálculo matricial vectorizado (alta velocidad en mallas)
import pandas as pd               # Para manejar la tabla dinámica de vértices (X, Y)
import plotly.graph_objects as go # Para generar gráficos interactivos (contorno y mapas de calor)
import streamlit as st            # Framework de la interfaz web

# --- CONFIGURACIÓN GENERAL DE LA PÁGINA ---
# Define el título en la pestaña del navegador y usa todo el ancho disponible ('wide')
st.set_page_config(page_title='Damy & Casales', layout='wide')

# Encabezado principal
st.title('DISTRIBUCIÓN DE ESFUERZOS')
st.caption(
    'Integración analítica para áreas irregulares: **Damy & Casales (1985)**  \n'
    'Modelos constitutivos: **Boussinesq (1885)** • **Westergaard (1938)** • **Fröhlich (1934)**'
)
# ====================================================== #
#              FUNCIONES GEOMÉTRICAS Y MOTOR             #
# ====================================================== #
def calcular_area_y_centroide(verts):
    # Calcula el área orientada y el centro geométrico (centroide Xc, Yc)
    # de cualquier polígono usando la fórmula del cordón (Shoelace Formula).
    x = verts[:, 0]                      # Vector con todas las coordenadas X
    y = verts[:, 1]                      # Vector con todas las coordenadas Y
    x_sig = np.roll(x, -1)               # Desplaza X una posición (X_i+1); el último se une con el primero
    y_sig = np.roll(y, -1)               # Desplaza Y una posición (Y_i+1); el último se une con el primero

    cruz = x * y_sig - x_sig * y         # Producto cruz de cada segmento (igual al determinante F respecto al origen)
    area_orientada = 0.5 * np.sum(cruz)  # Positiva si los vértices están en sentido antihorario

    # Evita división por cero si los vértices son colineales (área = 0)
    if abs(area_orientada) < 1e-12:
        return 0.0, float(np.mean(x)), float(np.mean(y))

    # Fórmulas exactas del centroide de un polígono cerrado
    xc = np.sum((x + x_sig) * cruz) / (6.0 * area_orientada)
    yc = np.sum((y + y_sig) * cruz) / (6.0 * area_orientada)
    return float(area_orientada), float(xc), float(yc)


def esfuerzo_damy_matriz(X_grid, Y_grid, Z_grid, verts, q, modelo='Boussinesq', mu=0.30):
    # Implementación vectorizada (NumPy) de las ecuaciones (11), (12), (13) y (14) del paper de Damy y Casales (1985).
    # Acepta tanto escalares (consulta puntual) como matrices 2D completas (mapas de calor).
    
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

        # Diferencias y longitud L del lado actual (ESCALARES, usando los vértices)
        dx = x2 - x1
        dy = y2 - y1
        L = float(np.hypot(dx, dy))      # Ahora L es un solo número float
        if L < 1e-12:                    # Ya funciona sin error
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

def resetear_calculo():
    st.session_state['calculado_mod3'] = False

# ====================================================== #
#        1. GEOMETRÍA + VISTA PRELIMINAR (3 COLUMNAS)    #
# ====================================================== #
# Valores iniciales de ejemplo (rectángulo 30x50 ejemplo)
DEFAULT_VERTS = pd.DataFrame(
    [(0, 0),
     (10, 0),
     (10, 3),
     (7, 3),
     (7, 10),
     (10, 10),
     (10, 13),
     (0, 13),
     (0, 10),
     (3, 10),
     (3, 3),
     (0, 3),
     ],
    columns=['X (m)', 'Y (m)'],
    dtype=float,
)

with st.expander('Geometría y Vista Preliminar', expanded=True):
    
    st.info("• Ingresa los vértices en **sentido antihorario :material/replay:**.  \n"
            "• El número de vértices se detecta automáticamente.  \n"
            "• Cuando el polígono y el sentido de los vértices sean correctos, presiona **CALCULAR**.")
    
    # --- BARRA SUPERIOR DE ORIGEN DE DATOS EN 4 COLUMNAS ---
    c_origen, c_archivo, c_separador, c_xy = st.columns(4)

    # Tabla base por defecto (se usará si está en 'Manual' o mientras no haya archivo válido)
    df_base = DEFAULT_VERTS.copy()
    df_raw = None
    cols = []
    error_lectura = None

    # COLUMNA 1: Origen datos
    with c_origen:
        origen_datos = st.radio(
            '**Origen de datos:**',
            ['Manual', 'Archivo'],
            index=0,
            on_change=resetear_calculo,
            #horizontal=True,
            #label_visibility='collapsed',
        )
    modo_archivo = (origen_datos == 'Archivo')    

    # COLUMNA 2: Archivo (bloqueado en manual, visible con archivo)
    with c_archivo:
        archivo = st.file_uploader(
            '**Sube un archivo:**',
            type=['csv', 'txt'],
            disabled=not modo_archivo,
            on_change=resetear_calculo,
            help='Formatos permitidos **(CSV, TXT)**. Puede tener 2 o más columnas **(ID, X, Y, N, E)**.',
        )
    hay_archivo = modo_archivo and (archivo is not None)

    # COLUMNA 3: Encabezados y separador (bloqueado en manual, visible con archivo)
    with c_separador:
        encabezado_opcion = st.selectbox(
            '**1ra fila son títulos:**',
            ['Sí', 'No'],
            index=0,
            disabled=not hay_archivo,
            on_change=resetear_calculo,
        )
        tiene_encabezado = (encabezado_opcion == 'Sí')

        sep_opcion = st.selectbox(
            '**Separador:**',
            ['Coma (,)', 'Punto y coma (;)', 'Tabulación'],
            index=0,
            disabled=not hay_archivo,
            on_change=resetear_calculo,
        )

    sep_map = {'Coma (,)': ',', 'Punto y coma (;)': ';', 'Tabulación': '\t'}
    header_val = 0 if tiene_encabezado else None

    # Lectura previa del archivo (necesaria para poblar los selectbox de X e Y en la columna 4)
    if hay_archivo:
        try:
            df_raw = pd.read_csv(archivo, sep=sep_map[sep_opcion], header=header_val)
            if not tiene_encabezado:
                df_raw.columns = [f'Columna {i+1}' for i in range(len(df_raw.columns))]
            cols = list(df_raw.columns)
            if len(cols) < 2:
                error_lectura = 'El archivo debe tener al menos 2 columnas (X e Y).'
        except Exception as e:
            error_lectura = f'No se pudo leer el archivo: {e}'

    # Autodetección de índices X e Y (si no hay archivo válido, usa placeholders)
    tiene_cols_validas = hay_archivo and (df_raw is not None) and (len(cols) >= 2) and (error_lectura is None)

    if tiene_cols_validas:
        idx_x = next((i for i, c in enumerate(cols) if 'x' in str(c).lower()), 0)
        idx_y = next((i for i, c in enumerate(cols) if 'y' in str(c).lower()), 1)
        if idx_x == idx_y:
            idx_y = (idx_x + 1) % len(cols)
        opciones_xy = cols
    else:
        opciones_xy = ['—']
        idx_x, idx_y = 0, 0

    # COLUMNA 4: Seleccion de X e Y (visible siempre, bloqueada si no hay archivo válido)
    with c_xy:
        col_x = st.selectbox(
            '**Columna X:**',
            opciones_xy,
            index=idx_x,
            disabled=not tiene_cols_validas,
            on_change=resetear_calculo,
        )
        col_y = st.selectbox(
            '**Columna Y:**',
            opciones_xy,
            index=idx_y,
            disabled=not tiene_cols_validas,
            on_change=resetear_calculo,
        )

    # Si hubo error de lectura o sentido horario, se muestran debajo de las 4 columnas
    slot_alertas = st.container()
    if error_lectura:
        slot_alertas.error(error_lectura)

    # Si todo es válido, extrae y convierte las columnas X e Y a float para el data_editor
    if tiene_cols_validas:
        df_base = pd.DataFrame({
            'X (m)': pd.to_numeric(df_raw[col_x], errors='coerce'),
            'Y (m)': pd.to_numeric(df_raw[col_y], errors='coerce'),
        }).dropna().reset_index(drop=True)

   
    # --- Distribución en 3 columnas: [Tabla | Gráfico Preview | Botón Calcular] ---
    col_tabla, col_prev, col_ctrl = st.columns([1.0, 2.0, 0.8])
    alto_grafico=410

    # --- COLUMNA 1: TABLA DE COORDENADAS ---
    with col_tabla:
        
        # --- COLUMNA 1: TABLA DE COORDENADAS ---        
        nombre_arc = archivo.name if hay_archivo else 'none'
        key_editor = f'editor_{origen_datos}_{nombre_arc}_{tiene_encabezado}_{sep_opcion}_{col_x}_{col_y}'

        df_verts = st.data_editor(
            df_base,
            num_rows='dynamic',
            height=alto_grafico,
            width="stretch",
            hide_index=False,
            key=key_editor,
            on_change=resetear_calculo,
            column_config={
                'X (m)': st.column_config.NumberColumn('X (m)', format='%.2f'),
                'Y (m)': st.column_config.NumberColumn('Y (m)', format='%.2f'),
            },
        )
        
        # Elimina filas vacías y convierte a arreglo NumPy de tamaño (n, 2)
        vertices = df_verts.dropna().to_numpy(dtype=float)

        # Validación mínima: se necesitan al menos 3 vértices para formar un polígono
        if len(vertices) < 3:
            st.error('Ingresa al menos 3 vértices válidos.')
            st.stop()

        # Calcula área orientada y centro geométrico (centroide)
        area_signed, xc, yc = calcular_area_y_centroide(vertices)

        # Solo notifica al usuario debajo del control de error en las 4 columnas de árriba
        if area_signed < 0:
            slot_alertas.warning(
                'Los vértices están en **sentido horario**. '
                'Verifica el orden en la tabla para trabajar en **sentido antihorario**.'
            )

    # Límites geométricos del polígono (para márgenes, sidebar y gráficos)
    x_v, y_v = vertices[:, 0], vertices[:, 1]
    x_min_p, x_max_p = float(np.min(x_v)), float(np.max(x_v))
    y_min_p, y_max_p = float(np.min(y_v)), float(np.max(y_v))
    dim_ref = max(x_max_p - x_min_p, y_max_p - y_min_p, 1.0)

    # Márgenes proporcionales en los 4 lados (semejante a la Fig. 2 del Módulo 1)
    margen = 0.5 * dim_ref
    x_lo, x_hi = x_min_p - margen, x_max_p + margen
    y_lo, y_hi = y_min_p - margen, y_max_p + margen

    # Arreglos cerrados (repiten el primer punto al final) para dibujar el polígono
    x_poly = np.append(x_v, x_v[0])
    y_poly = np.append(y_v, y_v[0])

    # --- COLUMNA 2: GRÁFICO PREVIEW ---
    with col_prev:
        fig_prev = go.Figure()
        fig_prev.add_trace(go.Scatter(
            x=x_poly, y=y_poly,
            mode='lines+markers+text',
            fill='toself', #cerramos el poligono
            fillcolor='rgba(30, 136, 229, 0.15)', #relleno pligono
            line=dict(color='#1565c0', width=2.5),
            marker=dict(color='#0d47a1', size=8),
            text=[f'V{i+1}' for i in range(len(vertices))] + [''], #Al poner '', evitas que Plotly vuelva a dibujar la etiqueta V1 encimada sobre el primer punto.
            textfont=dict(size=12,color='black',),
            textposition='top center',
            hovertemplate='X: %{x:.2f} m<br>Y: %{y:.2f} m<extra></extra>',
        ))
        fig_prev.add_trace(go.Scatter(
            x=[xc], y=[yc],
            mode='markers',
            marker=dict(color='#d32f2f', size=10, symbol='circle'),
            #text=[f'CG ({xc:.2f}, {yc:.2f})'],
            #textposition='top center',
            hovertemplate='Xc: %{x:.2f} m<br>Yc: %{y:.2f} m<extra></extra>',
        ))
        fig_prev.add_annotation(
                x=xc, y=yc,
                text=f' CG ({xc:.2f}, {yc:.2f}) ',
                showarrow=False,
                yshift=15,
                xanchor='center',
                font=dict(color='black', size=11),
                bgcolor='rgba(250,250,250,1)',
        )
        fig_prev.add_shape(
            type='line', x0=x_lo, x1=x_hi, y0=yc, y1=yc,
            line=dict(color='#d32f2f', width=1.5, dash='dash'),
        )
        fig_prev.update_xaxes(
            title=dict(text='X (m)', font=dict(size=12, color='black')),
            range=[x_lo, x_hi], constrain='domain', showgrid=True, mirror=True,
            showline=True, linecolor='black', ticks='outside', minor_ticks='outside',
            tickcolor='black', tickfont=dict(size=12, color='black')
        )
        fig_prev.update_yaxes(
            title=dict(text='Y (m)', font=dict(size=12, color='black')),
            range=[y_lo, y_hi], constrain='domain', scaleanchor='x', scaleratio=1,
            showgrid=True, mirror=True, showline=True, linecolor='black', ticks='outside',
            minor_ticks='outside', tickcolor='black', tickfont=dict(size=12, color='black')
        )
        fig_prev.update_layout(height=alto_grafico, margin=dict(t=40, b=0, l=50, r=20), showlegend=False)
        st.plotly_chart(fig_prev, width="stretch")

    # --- COLUMNA 3: BOTÓN CALCULAR ---
    with col_ctrl:
        st.metric('Vértices', f'{len(vertices)}', icon=':material/polyline:', border=True)
        st.metric('Área', f'{area_signed:,.2f} m²', icon=':material/area_chart:', border=True)
        st.metric('Centroide', f'({xc:.2f}, {yc:.2f}) m', icon=':material/my_location:', border=True)
        
        if st.button('CALCULAR', type='primary', width="stretch", icon=':material/sprint:'):
            st.session_state['calculado_mod3'] = True

# ====================================================== #
#              PANEL LATERAL (ENTRADAS)                  #
# ====================================================== #
st.sidebar.header('Datos de Entrada')

with st.sidebar.expander('Generales', expanded=False):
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
        min_value=0.0, max_value=float(z_max), value=round(min(0.1 * dim_ref, z_max), 2), step=0.1, format='%.2f'
    )

# Contenedor reservado para mantener la Consulta Puntual arriba de "Opciones de Gráfico"
slot_consulta = st.sidebar.container()

with st.sidebar.expander('Opciones de Gráfico', expanded=False):
    esc = st.select_slider(
        'Resolución de cuadrícula (m)',
        options=[0.05, 0.10, 0.20, 0.25, 0.50, 1.00], value=0.10,
    )
    tick_size = st.slider('Tamaño etiquetas isóbaras', min_value=8, max_value=16, value=12, step=1)
    ejes_size = st.slider('Tamaño etiquetas ejes', min_value=8, max_value=16, value=10, step=1)
    titulos_size = st.slider('Tamaño títulos', min_value=8, max_value=16, value=12, step=1)

# ====================================================== #
#           CÁLCULO MATRICIAL Y RESULTADOS               #
# ====================================================== #
# Ejecuta el cálculo pesado solo después de confirmar en el botón CALCULAR
if st.session_state.get('calculado_mod3', False):
    t0 = default_timer()  # Inicio del cronómetro

    # Redondea los límites al múltiplo exacto de 'esc'
    x_lo_g = np.floor(x_lo / esc) * esc
    x_hi_g = np.ceil(x_hi / esc) * esc
    y_lo_g = np.floor(y_lo / esc) * esc
    y_hi_g = np.ceil(y_hi / esc) * esc
    z_max_g = np.ceil(z_max / esc) * esc

    # Vectores unidimensionales con paso exacto 'esc'
    x_vec = np.round(np.arange(x_lo_g, x_hi_g + 0.5 * esc, esc), 6)
    y_vec = np.round(np.arange(y_lo_g, y_hi_g + 0.5 * esc, esc), 6)
    z_vec = np.round(np.arange(0.0, z_max_g + 0.5 * esc, esc), 6)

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
            value=float(round(xc, 2)), step=float(esc), format='%.2f'
        )
        y_pt = st.number_input(
            'Coordenada Y (m)', min_value=float(y_lo), max_value=float(y_hi),
            value=float(round(yc, 2)), step=float(esc), format='%.2f'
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

        with st.container(horizontal=True, vertical_alignment="center", gap="small"):
            paleta_v = st.selectbox(
                "Paleta Fig 1",
                options=["Jet", "Turbo", "Viridis", "Plasma", "Ninguno"],
                index=0,
                label_visibility="collapsed",
                key="paleta_damy_fig1",
                width=110,
            )
            ver_isob_v = st.toggle("Isóbaras", value=True, key="isob_damy_fig1")
            ver_labels_v = st.toggle(
                "Etiquetas",
                value=True,
                disabled=not ver_isob_v,
                key="labels_damy_fig1",
            )

        colorscale_v = "Jet" if paleta_v == "Ninguno" else paleta_v
        if paleta_v != "Ninguno" and ver_isob_v:
            contours_v = dict(
                coloring="heatmap",
                showlines=True,
                showlabels=ver_labels_v,
                labelfont=dict(size=tick_size, color="white"),
            )
            lw_v = 1
        elif paleta_v != "Ninguno" and not ver_isob_v:
            contours_v = dict(coloring="heatmap", showlines=False, showlabels=False)
            lw_v = 0
        elif paleta_v == "Ninguno" and ver_isob_v:
            contours_v = dict(
                coloring="lines",
                showlines=True,
                showlabels=ver_labels_v,
                labelfont=dict(size=tick_size, color="black"),
            )
            lw_v = 1
        else:
            contours_v = dict(coloring="none", showlines=False, showlabels=False)
            lw_v = 0

        fig_v = go.Figure()
        fig_v.add_trace(go.Contour(
            z=SV, x=x_vec, y=z_vec,
            colorscale=colorscale_v, zmin=0, zmax=q0,
            colorbar=dict(
                title=dict(text='Δσz<br>(kPa)', font=dict(size=titulos_size, color='black')),
                tickfont=dict(size=ejes_size, color='black'), ticks='outside',
            ),
            contours=contours_v,
            line=dict(color='rgba(255,255,255,1)', width=lw_v),
            hovertemplate='Dist. X : %{x:.2f} m<br>Prof. Z : %{y:.2f} m<br>Δσz : %{z:.3f} kPa<extra></extra>',
            name='Corte Vertical',
        ))
        # Línea horizontal marcando la profundidad Z de análisis
        fig_v.add_shape(
            type='line', x0=x_lo, x1=x_hi, y0=Z_eval, y1=Z_eval,
            line=dict(color='white' if paleta_v != "Ninguno" else 'black', width=2.5, dash='solid'),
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
            showgrid=(paleta_v == "Ninguno"), gridcolor='lightgray',
        )
        fig_v.update_yaxes(
            title=dict(text='Profundidad Z (m)', font=dict(size=titulos_size, color='black')),
            scaleanchor='x', scaleratio=1, constrain='domain', autorange='reversed',
            ticks='outside', minor_ticks='outside', tickcolor='black',
            tickfont=dict(size=ejes_size, color='black'),
            zeroline=False, showline=True, linewidth=1.0, linecolor='black', mirror=True,
            showgrid=(paleta_v == "Ninguno"), gridcolor='lightgray',
        )
        fig_v.update_layout(
            showlegend=False, height=560, margin=dict(t=55, b=40, l=60, r=20),
        )
        st.plotly_chart(
            fig_v, width="stretch",
            config={'toImageButtonOptions': {'format': 'png', 'filename': f'corte_damy_Z_{Z_eval:.2f}m', 'scale': 2}},
        )

    # --- GRÁFICO 2 (DERECHA): VISTA EN PLANTA X-Y ---
    with col_der:
        st.markdown(
            f"<h4 style='font-size: 16px; margin-bottom: 0;'>Fig 2. Vista en Planta a Z = {Z_eval:.2f} m</h4>",
            unsafe_allow_html=True,
        )

        with st.container(horizontal=True, vertical_alignment="center", gap="small"):
            paleta_p = st.selectbox(
                "Paleta Fig 2",
                options=["Jet", "Turbo", "Viridis", "Plasma", "Ninguno"],
                index=0,
                label_visibility="collapsed",
                key="paleta_damy_fig2",
                width=110,
            )
            ver_isob_p = st.toggle("Isóbaras", value=True, key="isob_damy_fig2")
            ver_labels_p = st.toggle(
                "Etiquetas",
                value=True,
                disabled=not ver_isob_p,
                key="labels_damy_fig2",
            )
            mostrar_poligono = st.toggle("Polígono", value=True, key="poly_damy_fig2")

        colorscale_p = "Jet" if paleta_p == "Ninguno" else paleta_p
        if paleta_p != "Ninguno" and ver_isob_p:
            contours_p = dict(
                coloring="heatmap",
                showlines=True,
                showlabels=ver_labels_p,
                labelfont=dict(size=tick_size, color="white"),
            )
            lw_p = 1
        elif paleta_p != "Ninguno" and not ver_isob_p:
            contours_p = dict(coloring="heatmap", showlines=False, showlabels=False)
            lw_p = 0
        elif paleta_p == "Ninguno" and ver_isob_p:
            contours_p = dict(
                coloring="lines",
                showlines=True,
                showlabels=ver_labels_p,
                labelfont=dict(size=tick_size, color="black"),
            )
            lw_p = 1
        else:
            contours_p = dict(coloring="none", showlines=False, showlabels=False)
            lw_p = 0

        fig_p = go.Figure()
        fig_p.add_trace(go.Contour(
            z=SP, x=x_vec, y=y_vec,
            colorscale=colorscale_p, zmin=0, zmax=q0,
            colorbar=dict(
                title=dict(text='Δσz<br>(kPa)', font=dict(size=titulos_size, color='black')),
                tickfont=dict(size=ejes_size, color='black'), ticks='outside',
            ),
            contours=contours_p,
            line=dict(color='rgba(255,255,255,1)', width=lw_p),
            hovertemplate='Dist. X: %{x:.2f} m<br>Dist. Y: %{y:.2f} m<br>Δσz : %{z:.3f} kPa<extra></extra>',
            name='Vista en Planta',
        ))
        # Dibuja el contorno exacto del polígono sobre el mapa de calor
        if mostrar_poligono:
            fig_p.add_trace(go.Scatter(
                x=x_poly, y=y_poly, mode='lines+markers',
                line=dict(color='black', width=2.5),
                marker=dict(color="#ffffff", size=5),
                hoverinfo='skip', name='Polígono',
            ))
        # Línea punteada mostrando por dónde pasa el corte vertical (Y = Yc)
        fig_p.add_shape(
            type='line', x0=x_lo, x1=x_hi, y0=yc, y1=yc,
            line=dict(color='white' if paleta_p != "Ninguno" else 'black', width=2.5, dash='solid'),
        )
        fig_p.add_annotation(
            x=x_hi * 0.98, y=yc, text=f' Corte Yc = {yc:.2f} m ',
            showarrow=False, yshift=10, xanchor='right',
            font=dict(color='black', size=11), bgcolor='rgba(250,250,250,1)',
        )
        fig_p.update_xaxes(
            side='top', title=dict(text='Distancia X (m)', font=dict(size=titulos_size, color='black')),
            range=[x_lo, x_hi], constrain='domain', ticks='outside', minor_ticks='outside',
            tickcolor='black', tickfont=dict(size=ejes_size, color='black'),
            zeroline=False, showline=True, linewidth=1.0, linecolor='black', mirror=True,
            showgrid=(paleta_p == "Ninguno"), gridcolor='lightgray',
        )
        fig_p.update_yaxes(
            title=dict(text='Distancia Y (m)', font=dict(size=titulos_size, color='black')),
            scaleanchor='x', scaleratio=1, constrain='domain', ticks='outside', minor_ticks='outside',
            tickcolor='black', tickfont=dict(size=ejes_size, color='black'),
            zeroline=False, showline=True, linewidth=1.0, linecolor='black', mirror=True,
            showgrid=(paleta_p == "Ninguno"), gridcolor='lightgray',
        )
        fig_p.update_layout(
            showlegend=False, height=560, margin=dict(t=55, b=40, l=60, r=20),
        )
        st.plotly_chart(
            fig_p, width="stretch",
            config={'toImageButtonOptions': {'format': 'png', 'filename': f'planta_damy_Z_{Z_eval:.2f}m', 'scale': 2}},
        )