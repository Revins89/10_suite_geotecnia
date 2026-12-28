# © 2026 Cristhian Guanoluisa Erazo — CGE-Suite. Todos los derechos reservados.
import streamlit as st
import streamlit.components.v1 as components

st.title("CENTRO DE AYUDA")
st.caption(
    "Encuentra respuestas rápidas sobre el alcance, uso e interpretación de la suite, "
    "o envíanos un reporte si detectas alguna incidencia."
)

tab_faq, tab_reporte = st.tabs([
    ":material/quiz: Preguntas Frecuentes (FAQ)",
    ":material/bug_report: Reportar Incidencia o Sugerencia",
])

# --- PESTAÑA 1: PREGUNTAS FRECUENTES ---
with tab_faq:
    st.warning(
        "**Aviso de alcance académico:** Esta suite está orientada exclusivamente a fines "
        "**educativos**. Su uso en proyectos profesionales requiere el criterio "
        "de un especialista, respaldado por estudios en sitio, "
        "ensayos de laboratorio y la verificación de la normativa vigente.",
        icon=":material/school:",
    )
    
    with st.expander("¿Esta suite es un software de diseño definitivo para proyectos profesionales?", expanded=True):
        st.markdown(
            "No, la **Suite de Ingeniería (CGE-Suite)** es una herramienta de carácter "
            "**estrictamente académico y educativo**, desarrollada para apoyar la comprensión "
            "visual y la verificación preliminar de los principios clásicos de la mecánica de suelos.\n\n"
            "Los resultados obtenidos **no sustituyen** el criterio de un ingeniero geotécnico "
            "calificado, ni el estudio de suelos en sitio, ni el cumplimiento de las normativas "
            "de diseño vigentes. Para aplicaciones profesionales deben prevalecer otros criterios "
            "de análisis, ensayos de campo/laboratorio y herramientas de diseño certificadas."
        )

    with st.expander("¿Cuáles son las hipótesis y limitaciones de los métodos implementados?"):
        st.markdown(
            "Los **módulos de Distribución de Esfuerzos** emplean soluciones analíticas "
            "derivadas de la **teoría de la elasticidad**, diferenciando entre la teoría "
            "base y la formulación utilizada para su integración:\n\n"
            "- **Sección Regular y Superposición de Bulbos:** teoría de **Boussinesq (1885)** "
            "resuelta mediante la solución de **Fadum (1948)**.\n"
            "- **Sección Irregular:** solución exacta de **Damy & Casales (1985)**, que permite "
            "evaluar tres teorías clásicas: **Boussinesq (1885)**, **Westergaard (1938)** y "
            "**Fröhlich (1934)**.\n\n"
            "Estas formulaciones asumen un medio **homogéneo, isótropo y linealmente elástico** "
            "(o con anisotropía idealizada en Westergaard y factor de concentración en Fröhlich). "
            "En suelos reales (estratificados, heterogéneos, saturados o con nivel freático), "
            "el comportamiento real puede diferir de la solución analítica."
        )

    with st.expander("¿Qué sistema de unidades debo utilizar?"):
        st.markdown(
            "Todos los cálculos trabajan bajo el **Sistema Internacional de Unidades (SI)** "
            "en forma consistente: si ingresas las dimensiones (`B`, `L`, `Z`) en **metros (m)** "
            "y las cargas (`P`) en **kilonewtons (kN)**, tanto el esfuerzo de contacto (`q₀`) "
            "como el incremento de esfuerzo (`Δσz`) se obtienen en **kilopascales (kPa)** (`kN/m²`). "
            "Asegúrate de no mezclar unidades de otros sistemas (por ejemplo `t/m²`, `kg/cm²` , `lb/plg²` o `psi`) "
            "sin realizar la conversión previa."
        )

    with st.expander(
        "Distribución de Esfuerzos: ¿Por qué el valor que leo en el gráfico no coincide exactamente con mi cálculo manual?"):
        st.markdown(
            "1. **Verifica la profundidad `Z`:** asegúrate de que la vista en planta (`X–Y`) esté "
            "configurada a la misma profundidad que estás revisando en el corte vertical (`X–Z`).\n"
            "2. **Resolución de la malla:** el gráfico interpola sobre una grilla discreta; pasa el "
            "cursor sobre la curva o revisa las tarjetas de métricas para ver el valor exacto.\n"
            "3. **Coordenadas y simetría:** revisa que el origen de tu cálculo manual coincida con "
            "el centro o el vértice de referencia del módulo."
        )

    with st.expander("¿Puedo usar las gráficas o resultados en tesis, deberes o informes académicos?"):
        st.markdown(
            "Sí, la herramienta es de libre acceso para fines académicos y de investigación. "
            "Si deseas citarla bajo normas **APA (7.ª edición)**, puedes usar el siguiente formato:\n\n"
            "**Referencia bibliográfica:**\n"
            "> Guanoluisa Erazo, C. (2026). *CGE-Suite* (Versión 1.0) [Software / Aplicación web]. "
            "https://cge-suite.streamlit.app\n\n"
            "**Cita en el texto:**\n"
            "- Parentética: `(Guanoluisa Erazo, 2026)`\n"
            "- Narrativa: `Según Guanoluisa Erazo (2026), en CGE-Suite...`"
        )

# --- PESTAÑA 2: FORMULARIO GOOGLE FORMS ---
with tab_reporte:
    # Reemplaza estas dos URLs cuando crees tu formulario en Google Forms
    GOOGLE_FORM_EMBED_URL = (
        "https://docs.google.com/forms/d/e/1FAIpQLSdGM-Yqbj-9Sg8NV565zpFMEhKN5Ya9j3ZUG2mYlyrajHJiIg/viewform?embedded=true"
    )
    GOOGLE_FORM_DIRECT_URL = (
        "https://docs.google.com/forms/d/e/1FAIpQLSdGM-Yqbj-9Sg8NV565zpFMEhKN5Ya9j3ZUG2mYlyrajHJiIg/viewform"
    )

    col1, col2 = st.columns([3, 1], vertical_alignment="center")
    with col1:
        st.info(
            "**Consejo:** Si reportas un posible error de cálculo, adjunta una captura "
            "donde se vean los datos ingresados (`B`, `L`, `Z`, `q₀`, etc.) y el gráfico.",
            icon=":material/screenshot_monitor:",
        )
    with col2:
        st.link_button(
            "Abrir en pestaña nueva",
            GOOGLE_FORM_DIRECT_URL,
            icon=":material/open_in_new:",
            width="stretch",
        )

    with st.container(border=True):
        components.iframe(GOOGLE_FORM_EMBED_URL, height=820, scrolling=True)