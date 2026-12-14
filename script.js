
"use strict";

const $ = id => document.getElementById(id);

let tipoActual = "varianza";
let ultimoResultado = null;

const formato = (n, decimales = 6) => {
    if (!Number.isFinite(n)) return "No definido";

    return Number(n).toLocaleString("es-BO", {
        maximumFractionDigits: decimales,
        minimumFractionDigits: 0
    });
};

const logGamma = z => {
    const coeficientes = [
        676.5203681218851,
        -1259.1392167224028,
        771.3234287776531,
        -176.6150291621406,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7
    ];

    if (z <= 0) {
        throw new Error("Argumento no válido para la función Gamma.");
    }

    if (z < 0.5) {
        return Math.log(Math.PI)
            - Math.log(Math.sin(Math.PI * z))
            - logGamma(1 - z);
    }

    z -= 1;

    let x = 0.99999999999980993;

    for (let i = 0; i < coeficientes.length; i++) {
        x += coeficientes[i] / (z + i + 1);
    }

    const t = z + 7.5;

    return (
        0.5 * Math.log(2 * Math.PI)
        + (z + 0.5) * Math.log(t)
        - t
        + Math.log(x)
    );
};

const gammaPQ = (a, x) => {
    if (!(a > 0) || x < 0 || Number.isNaN(x)) {
        throw new Error("Argumentos no válidos para Gamma incompleta.");
    }

    if (x === 0) return { p: 0, q: 1 };
    if (x === Infinity) return { p: 1, q: 0 };

    const factor = Math.exp(
        -x + a * Math.log(x) - logGamma(a)
    );

    if (x < a + 1) {
        let sum = 1 / a;
        let term = sum;
        let ap = a;

        for (let n = 1; n <= 10000; n++) {
            ap++;
            term *= x / ap;
            sum += term;

            if (Math.abs(term) <= Math.abs(sum) * 1e-14) {
                break;
            }
        }

        const p = Math.max(0, Math.min(1, sum * factor));

        return {
            p,
            q: Math.max(0, 1 - p)
        };
    }

    let b = x + 1 - a;
    let c = 1 / 1e-300;
    let d = 1 / b;
    let h = d;

    for (let i = 1; i <= 10000; i++) {
        const an = -i * (i - a);

        b += 2;
        d = an * d + b;

        if (Math.abs(d) < 1e-300) d = 1e-300;

        c = b + an / c;

        if (Math.abs(c) < 1e-300) c = 1e-300;

        d = 1 / d;

        const delta = d * c;

        h *= delta;

        if (Math.abs(delta - 1) < 1e-14) {
            break;
        }
    }

    const q = Math.max(0, Math.min(1, factor * h));

    return {
        p: Math.max(0, 1 - q),
        q
    };
};

const chiPDF = (x, df) => {
    if (df <= 0 || x < 0) return 0;

    if (x === 0) {
        if (df < 2) return Infinity;
        if (df === 2) return 0.5;
        return 0;
    }

    const a = df / 2;

    const logValue =
        (a - 1) * Math.log(x)
        - x / 2
        - a * Math.log(2)
        - logGamma(a);

    return Math.exp(logValue);
};

const chiCDF = (x, df) => {
    if (x <= 0) return 0;

    return gammaPQ(df / 2, x / 2).p;
};

const chiSF = (x, df) => {
    if (x <= 0) return 1;

    return gammaPQ(df / 2, x / 2).q;
};

const chiQuantile = (prob, df) => {
    if (df <= 0 || prob < 0 || prob > 1) {
        throw new Error("Probabilidad o grados de libertad no válidos.");
    }

    if (prob === 0) return 0;
    if (prob === 1) return Infinity;

    let inferior = 0;
    let superior = Math.max(1, df);

    while (chiCDF(superior, df) < prob) {
        superior *= 2;

        if (!Number.isFinite(superior) || superior > 1e15) {
            throw new Error("No fue posible encontrar el valor crítico.");
        }
    }

    for (let i = 0; i < 120; i++) {
        const medio = (inferior + superior) / 2;

        if (chiCDF(medio, df) < prob) {
            inferior = medio;
        } else {
            superior = medio;
        }
    }

    return (inferior + superior) / 2;
};

const parseVector = text => {
    if (!text.trim()) {
        throw new Error("Introduce datos numéricos.");
    }

    const tokens = text.trim().split(/[\s,;]+/);

    const values = tokens.map(Number);

    if (values.some(v => !Number.isFinite(v))) {
        throw new Error("El vector contiene valores no numéricos.");
    }

    return values;
};

const parseMatrix = text => {
    if (!text.trim()) {
        throw new Error("Introduce una tabla de frecuencias.");
    }

    const rows = text.trim().split(/\n+/);

    const matrix = rows.map(row =>
        row.trim().split(/[,;\s]+/).map(Number)
    );

    const columns = matrix[0].length;

    if (matrix.some(row => row.length !== columns)) {
        throw new Error(
            "Todas las filas deben tener la misma cantidad de columnas."
        );
    }

    if (matrix.some(row => row.some(v =>
        !Number.isFinite(v) ||
        v < 0 ||
        !Number.isInteger(v)
    ))) {
        throw new Error(
            "Las frecuencias deben ser números enteros no negativos."
        );
    }

    if (matrix.length < 2 || columns < 2) {
        throw new Error(
            "La tabla necesita al menos dos filas y dos columnas."
        );
    }

    return matrix;
};

const media = values =>
    values.reduce((a, b) => a + b, 0) / values.length;

const sampleVariance = values => {
    const m = media(values);

    return values.reduce(
        (sum, x) => sum + (x - m) ** 2,
        0
    ) / (values.length - 1);
};

const validateNames = (text, count, label) => {
    const names = text.split(",").map(x => x.trim());

    if (names.length !== count || names.some(x => !x)) {
        throw new Error(
            `Introduce exactamente ${count} nombres para ${label}.`
        );
    }

    return names;
};

const getCommonResult = (
    chi,
    df,
    alpha,
    p,
    criticals,
    alternative
) => {
    const t = 0.1;

    return {
        chi,
        df,
        alpha,
        p,
        criticals,
        alternative,
        mean: df,
        variance: 2 * df,
        deviation: Math.sqrt(2 * df),
        mode: Math.max(df - 2, 0),
        t,
        mgf: Math.pow(1 - 2 * t, -df / 2),
        pdf: chiPDF(chi, df)
    };
};

const calculateVariance = alpha => {
    const values = parseVector($("varianceData").value);

    if (values.length < 2) {
        throw new Error(
            "Se necesitan al menos dos observaciones."
        );
    }

    const variance0 = Number($("hypVariance").value);

    if (!Number.isFinite(variance0) || variance0 <= 0) {
        throw new Error(
            "La varianza propuesta debe ser positiva."
        );
    }

    const n = values.length;
    const df = n - 1;
    const m = media(values);
    const s2 = sampleVariance(values);
    const sd = Math.sqrt(s2);

    const chi = df * s2 / variance0;

    const alternative = $("varianceAlternative").value;

    let p;
    let criticals;

    if (alternative === "two") {
        p = Math.min(
            1,
            2 * Math.min(
                chiCDF(chi, df),
                chiSF(chi, df)
            )
        );

        criticals = [
            chiQuantile(alpha / 2, df),
            chiQuantile(1 - alpha / 2, df)
        ];

    } else if (alternative === "greater") {
        p = chiSF(chi, df);

        criticals = [
            chiQuantile(1 - alpha, df)
        ];

    } else {
        p = chiCDF(chi, df);

        criticals = [
            chiQuantile(alpha, df)
        ];
    }

    const result = getCommonResult(
        chi, df, alpha, p, criticals, alternative
    );

    result.type = "varianza";
    result.n = n;
    result.values = values;
    result.sampleMean = m;
    result.sampleVariance = s2;
    result.sampleDeviation = sd;
    result.variance0 = variance0;

    if (alternative === "two") {
        result.h0 = `σ² = ${variance0}`;
        result.h1 = `σ² ≠ ${variance0}`;
    } else if (alternative === "greater") {
        result.h0 = `σ² ≤ ${variance0}`;
        result.h1 = `σ² > ${variance0}`;
    } else {
        result.h0 = `σ² ≥ ${variance0}`;
        result.h1 = `σ² < ${variance0}`;
    }

    return result;
};

const calculateIndependence = alpha => {
    const observed = parseMatrix(
        $("independenceData").value
    );

    const rows = observed.length;
    const columns = observed[0].length;

    const rowNames = validateNames(
        $("rowNames").value,
        rows,
        "las filas"
    );

    const columnNames = validateNames(
        $("columnNames").value,
        columns,
        "las columnas"
    );

    const rowTotals = observed.map(
        row => row.reduce((a, b) => a + b, 0)
    );

    const columnTotals = Array.from(
        { length: columns },
        (_, j) => observed.reduce(
            (sum, row) => sum + row[j],
            0
        )
    );

    const total = rowTotals.reduce((a, b) => a + b, 0);

    if (total <= 0) {
        throw new Error(
            "El total de frecuencias debe ser positivo."
        );
    }

    if (
        rowTotals.some(v => v === 0) ||
        columnTotals.some(v => v === 0)
    ) {
        throw new Error(
            "No se permiten filas o columnas con total cero."
        );
    }

    const expected = observed.map((row, i) =>
        row.map((value, j) =>
            rowTotals[i] * columnTotals[j] / total
        )
    );

    const df = (rows - 1) * (columns - 1);

    let chi = 0;

    const contributions = observed.map((row, i) =>
        row.map((value, j) => {
            const e = expected[i][j];

            const contribution =
                (value - e) ** 2 / e;

            chi += contribution;

            return contribution;
        })
    );

    const p = chiSF(chi, df);

    const critical = chiQuantile(1 - alpha, df);

    const result = getCommonResult(
        chi,
        df,
        alpha,
        p,
        [critical],
        "right"
    );

    result.type = "independencia";
    result.observed = observed;
    result.expected = expected;
    result.contributions = contributions;
    result.rowNames = rowNames;
    result.columnNames = columnNames;
    result.rowTotals = rowTotals;
    result.columnTotals = columnTotals;
    result.total = total;

    result.minimumExpected = Math.min(
        ...expected.flat()
    );

    result.smallExpectedCount = expected.flat().filter(
        value => value < 5
    ).length;

    result.h0 = "Las variables son independientes.";
    result.h1 = "Las variables están relacionadas.";

    return result;
};

const calculateGoodness = alpha => {
    const observed = parseVector(
        $("observedGoodness").value
    );

    const expected = parseVector(
        $("expectedGoodness").value
    );

    if (observed.length < 2) {
        throw new Error(
            "Se necesitan al menos dos categorías."
        );
    }

    if (observed.length !== expected.length) {
        throw new Error(
            "Los vectores observados y esperados deben tener la misma cantidad de elementos."
        );
    }

    if (observed.some(v =>
        v < 0 || !Number.isInteger(v)
    )) {
        throw new Error(
            "Las frecuencias observadas deben ser enteros no negativos."
        );
    }

    if (expected.some(v => v <= 0)) {
        throw new Error(
            "Las frecuencias esperadas deben ser positivas."
        );
    }

    const names = validateNames(
        $("goodnessNames").value,
        observed.length,
        "las categorías"
    );

    const totalObserved = observed.reduce(
        (a, b) => a + b, 0
    );

    const totalExpected = expected.reduce(
        (a, b) => a + b, 0
    );

    if (totalObserved <= 0) {
        throw new Error(
            "La suma de frecuencias debe ser positiva."
        );
    }

    if (
        Math.abs(totalObserved - totalExpected) >
        1e-8 * Math.max(1, totalObserved)
    ) {
        throw new Error(
            "Las frecuencias observadas y esperadas deben sumar lo mismo."
        );
    }

    const parameters = Number(
        $("estimatedParameters").value
    );

    if (
        !Number.isInteger(parameters) ||
        parameters < 0 ||
        parameters >= observed.length - 1
    ) {
        throw new Error(
            "La cantidad de parámetros estimados no es válida."
        );
    }

    const df = observed.length - 1 - parameters;

    const contributions = observed.map(
        (value, i) =>
            (value - expected[i]) ** 2 / expected[i]
    );

    const chi = contributions.reduce(
        (a, b) => a + b,
        0
    );

    const p = chiSF(chi, df);

    const critical = chiQuantile(1 - alpha, df);

    const result = getCommonResult(
        chi,
        df,
        alpha,
        p,
        [critical],
        "right"
    );

    result.type = "bondad";
    result.observed = observed;
    result.expected = expected;
    result.contributions = contributions;
    result.names = names;
    result.parameters = parameters;
    result.minimumExpected = Math.min(...expected);

    result.h0 =
        "Las frecuencias observadas siguen la distribución teórica propuesta.";

    result.h1 =
        "Las frecuencias observadas no siguen la distribución teórica propuesta.";

    return result;
};

const createTable = (headers, rows) => {
    const table = document.createElement("table");

    const thead = document.createElement("thead");
    const headerRow = document.createElement("tr");

    headers.forEach(name => {
        const th = document.createElement("th");
        th.textContent = name;
        headerRow.appendChild(th);
    });

    thead.appendChild(headerRow);
    table.appendChild(thead);

    const tbody = document.createElement("tbody");

    rows.forEach(row => {
        const tr = document.createElement("tr");

        row.forEach(value => {
            const td = document.createElement("td");
            td.textContent = String(value);
            tr.appendChild(td);
        });

        tbody.appendChild(tr);
    });

    table.appendChild(tbody);

    return table;
};

const showTables = tables => {
    const panel = $("frequencyPanel");
    const title = $("frequencyTitle");
    const mainTable = $("frequencyTable");

    panel.classList.remove("hidden");

    const extra = $("frequencyExtraTables");

    if (extra) extra.remove();

    mainTable.replaceChildren();

    title.textContent = tables[0].title;

    const firstTable = createTable(
        tables[0].headers,
        tables[0].rows
    );

    mainTable.replaceWith(firstTable);
    firstTable.id = "frequencyTable";

    const container = document.createElement("div");
    container.id = "frequencyExtraTables";

    for (let i = 1; i < tables.length; i++) {
        const section = document.createElement("section");
        section.style.marginTop = "26px";

        const heading = document.createElement("h3");
        heading.textContent = tables[i].title;
        heading.style.fontSize = "14px";
        heading.style.marginBottom = "12px";

        const table = createTable(
            tables[i].headers,
            tables[i].rows
        );

        section.append(heading, table);
        container.appendChild(section);
    }

    panel.appendChild(container);
};

const showSample = values => {
    $("sampleN").textContent = values.length;

    $("sampleMean").textContent = formato(
        media(values)
    );

    $("sampleVariance").textContent = formato(
        sampleVariance(values)
    );

    $("sampleDeviation").textContent = formato(
        Math.sqrt(sampleVariance(values))
    );

    $("samplePanel").classList.remove("hidden");
};

const hideExtraPanels = () => {
    $("frequencyPanel").classList.add("hidden");
    $("samplePanel").classList.add("hidden");
};

const clearExtraTables = () => {
    const extra = $("frequencyExtraTables");

    if (extra) extra.remove();
};

const drawDistribution = result => {
    const canvas = $("distributionChart");

    if (!canvas) return;

    const rect = canvas.getBoundingClientRect();

    if (!rect.width || !rect.height) return;

    const ratio = Math.min(
        window.devicePixelRatio || 1,
        2
    );

    canvas.width = Math.round(rect.width * ratio);
    canvas.height = Math.round(rect.height * ratio);

    const ctx = canvas.getContext("2d");

    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);

    const width = rect.width;
    const height = rect.height;

    ctx.clearRect(0, 0, width, height);

    const left = 70;
    const right = 28;
    const top = 35;
    const bottom = 58;

    const plotWidth = width - left - right;
    const plotHeight = height - top - bottom;

    if (plotWidth <= 0 || plotHeight <= 0) return;

    const df = result.df;

    const relevant = [
        result.chi,
        ...result.criticals.filter(Number.isFinite)
    ];

    const maxRelevant = Math.max(...relevant, 1);

    let xMax = Math.max(
        chiQuantile(0.999, df),
        maxRelevant * 1.2,
        df + 4 * Math.sqrt(2 * df),
        4
    );

    if (!Number.isFinite(xMax)) {
        xMax = Math.max(df * 4, maxRelevant * 1.5);
    }

    const start = 0.0005;
    const count = 1100;

    const points = [];

    for (let i = 0; i <= count; i++) {
        const x = start + (xMax - start) * i / count;

        points.push({
            x,
            y: chiPDF(x, df)
        });
    }

    const finiteValues = points
        .map(p => p.y)
        .filter(Number.isFinite);

    const maxDensity = Math.max(...finiteValues);

    const yMax = maxDensity * 1.2;

    const mapX = x =>
        left + (x / xMax) * plotWidth;

    const mapY = y =>
        top + plotHeight -
        (Math.min(y, yMax) / yMax) * plotHeight;

    const drawArea = (min, max) => {
        const a = Math.max(0, min);
        const b = Math.min(xMax, max);

        if (b <= a) return;

        const selected = points.filter(
            p => p.x >= a && p.x <= b
        );

        const all = [
            {
                x: a,
                y: chiPDF(Math.max(a, start), df)
            },
            ...selected,
            {
                x: b,
                y: chiPDF(b, df)
            }
        ];

        ctx.beginPath();

        ctx.moveTo(mapX(a), mapY(0));

        ctx.lineTo(
            mapX(all[0].x),
            mapY(all[0].y)
        );

        for (let i = 1; i < all.length; i++) {
            ctx.lineTo(
                mapX(all[i].x),
                mapY(all[i].y)
            );
        }

        ctx.lineTo(mapX(b), mapY(0));
        ctx.closePath();

        ctx.fillStyle = "rgba(189, 91, 83, 0.27)";
        ctx.fill();
    };

    if (result.type === "varianza") {
        if (result.alternative === "two") {
            drawArea(0, result.criticals[0]);
            drawArea(result.criticals[1], xMax);
        } else if (result.alternative === "greater") {
            drawArea(result.criticals[0], xMax);
        } else {
            drawArea(0, result.criticals[0]);
        }
    } else {
        drawArea(result.criticals[0], xMax);
    }

    ctx.strokeStyle = "#e5eae5";
    ctx.lineWidth = 1;
    ctx.font = "10px Segoe UI";
    ctx.fillStyle = "#77817a";

    for (let i = 0; i <= 5; i++) {
        const x = xMax * i / 5;
        const px = mapX(x);

        ctx.beginPath();
        ctx.moveTo(px, top);
        ctx.lineTo(px, top + plotHeight);
        ctx.stroke();

        ctx.textAlign = "center";

        ctx.fillText(
            formato(x, 1),
            px,
            top + plotHeight + 20
        );
    }

    for (let i = 0; i <= 4; i++) {
        const y = yMax * i / 4;
        const py = mapY(y);

        ctx.beginPath();
        ctx.moveTo(left, py);
        ctx.lineTo(left + plotWidth, py);
        ctx.stroke();

        ctx.textAlign = "right";

        ctx.fillText(
            formato(y, 3),
            left - 10,
            py + 3
        );
    }

    ctx.beginPath();

    points.forEach((point, i) => {
        const px = mapX(point.x);
        const py = mapY(point.y);

        if (i === 0) {
            ctx.moveTo(px, py);
        } else {
            ctx.lineTo(px, py);
        }
    });

    ctx.strokeStyle = "#285c49";
    ctx.lineWidth = 2.8;
    ctx.lineJoin = "round";
    ctx.stroke();

    const drawVertical = (
        value,
        color,
        label,
        dash
    ) => {
        if (value < 0 || value > xMax) return;

        const px = mapX(value);

        ctx.beginPath();
        ctx.setLineDash(dash);
        ctx.moveTo(px, top);
        ctx.lineTo(px, top + plotHeight);

        ctx.strokeStyle = color;
        ctx.lineWidth = 1.8;
        ctx.stroke();

        ctx.setLineDash([]);

        ctx.fillStyle = color;
        ctx.font = "bold 10px Segoe UI";

        ctx.textAlign =
            px > width - 125 ? "right" : "left";

        const labelX =
            px > width - 125 ? px - 5 : px + 5;

        ctx.fillText(
            `${label}: ${formato(value, 3)}`,
            labelX,
            top + 13
        );
    };

    result.criticals.forEach((critical, i) => {
        const label =
            result.criticals.length === 2
                ? i === 0
                    ? "Crítico inferior"
                    : "Crítico superior"
                : "Crítico";

        drawVertical(
            critical,
            "#bd5b53",
            label,
            [5, 4]
        );
    });

    drawVertical(
        result.chi,
        "#d5a85c",
        "Calculado",
        [3, 3]
    );

    ctx.strokeStyle = "#aeb8b0";
    ctx.lineWidth = 1.2;

    ctx.beginPath();
    ctx.moveTo(left, top);
    ctx.lineTo(left, top + plotHeight);
    ctx.lineTo(left + plotWidth, top + plotHeight);
    ctx.stroke();

    ctx.fillStyle = "#53645a";
    ctx.font = "11px Segoe UI";
    ctx.textAlign = "center";

    ctx.fillText(
        "Valores de Chi-cuadrado",
        left + plotWidth / 2,
        height - 9
    );

    ctx.save();

    ctx.translate(15, top + plotHeight / 2);
    ctx.rotate(-Math.PI / 2);

    ctx.fillText(
        "Densidad de probabilidad",
        0,
        0
    );

    ctx.restore();

    $("chartCaption").textContent =
        `Distribución Chi-cuadrado con ${df} grados de libertad. ` +
        (
            result.p < result.alpha
                ? "El estadístico pertenece a la región de rechazo."
                : "El estadístico no pertenece a la región de rechazo."
        );
};

const updateResults = result => {
    const rejected = result.p < result.alpha;

    $("decisionCard").classList.toggle(
        "reject",
        rejected
    );

    $("decisionIcon").textContent =
        rejected ? "!" : "✓";

    $("decisionTitle").textContent =
        rejected
            ? "Se rechaza H₀"
            : "No se rechaza H₀";

    $("decisionDescription").textContent =
        rejected
            ? `El valor p (${formato(result.p, 8)}) es menor que α (${result.alpha}). Existe evidencia estadística para apoyar la hipótesis alternativa.`
            : `El valor p (${formato(result.p, 8)}) es mayor o igual que α (${result.alpha}). No existe evidencia suficiente para rechazar la hipótesis nula.`;

    $("metricChi").textContent = formato(result.chi);
    $("metricDf").textContent = result.df;
    $("metricP").textContent = formato(result.p, 8);
    $("metricAlpha").textContent = formato(result.alpha);

    $("dfLabel").textContent = `gl = ${result.df}`;

    $("propertyMean").textContent = formato(result.mean);
    $("propertyVariance").textContent = formato(result.variance);
    $("propertyDeviation").textContent = formato(result.deviation);
    $("propertyMode").textContent = formato(result.mode);
    $("propertyMgf").textContent = formato(result.mgf);
    $("propertyPdf").textContent = formato(result.pdf);

    $("interpretationText").replaceChildren();

    const paragraphs = [
        `El estadístico calculado es ${formato(result.chi)} con ${result.df} grados de libertad.`,
        `El valor p obtenido es ${formato(result.p, 8)} y el nivel de significancia es ${formato(result.alpha)}.`,
        rejected
            ? "Como el valor p es menor que el nivel de significancia, se rechaza la hipótesis nula."
            : "Como el valor p es mayor o igual que el nivel de significancia, no se rechaza la hipótesis nula."
    ];

    paragraphs.forEach(text => {
        const p = document.createElement("p");
        p.textContent = text;

        $("interpretationText").appendChild(p);
    });

    if (result.type === "varianza") {
        const p = document.createElement("p");

        p.textContent =
            "Esta prueba requiere una muestra independiente procedente de una población normal.";

        $("interpretationText").appendChild(p);
    }

    if (
        result.type === "independencia" ||
        result.type === "bondad"
    ) {
        const count = result.type === "independencia"
            ? result.smallExpectedCount
            : result.expected.filter(v => v < 5).length;

        const total = result.type === "independencia"
            ? result.expected.flat().length
            : result.expected.length;

        const minimum = result.minimumExpected;

        const p = document.createElement("p");

        p.textContent =
            `La frecuencia esperada mínima es ${formato(minimum)}. ` +
            (
                minimum < 1 || count / total > 0.2
                    ? "Las frecuencias esperadas no cumplen la regla práctica de Cochran. La aproximación Chi-cuadrado puede ser poco fiable."
                    : "Las frecuencias esperadas cumplen la regla práctica habitual de Cochran."
            );

        $("interpretationText").appendChild(p);
    }

    $("formulaContent").replaceChildren();

    let formulas = [];

    if (result.type === "varianza") {
        formulas = [
            [
                "Varianza muestral",
                "s² = Σ(xᵢ − x̄)² / (n − 1)"
            ],
            [
                "Estadístico de prueba",
                "χ² = (n − 1)s² / σ₀²"
            ],
            [
                "Grados de libertad",
                "gl = n − 1"
            ],
            [
                "Valor p",
                result.alternative === "two"
                    ? "p = 2 min(F(χ²), 1 − F(χ²))"
                    : result.alternative === "greater"
                        ? "p = 1 − F(χ²)"
                        : "p = F(χ²)"
            ]
        ];
    }

    if (result.type === "independencia") {
        formulas = [
            [
                "Frecuencia esperada",
                "Eᵢⱼ = (Total fila × Total columna) / N"
            ],
            [
                "Estadístico Chi-cuadrado",
                "χ² = Σ (Oᵢⱼ − Eᵢⱼ)² / Eᵢⱼ"
            ],
            [
                "Grados de libertad",
                "gl = (filas − 1)(columnas − 1)"
            ],
            [
                "Valor p",
                "p = 1 − F(χ²)"
            ]
        ];
    }

    if (result.type === "bondad") {
        formulas = [
            [
                "Estadístico Chi-cuadrado",
                "χ² = Σ (Oᵢ − Eᵢ)² / Eᵢ"
            ],
            [
                "Grados de libertad",
                "gl = k − 1 − m"
            ],
            [
                "Valor p",
                "p = 1 − F(χ²)"
            ]
        ];
    }

    formulas.forEach(([title, formula]) => {
        const div = document.createElement("div");
        div.className = "formula-item";

        const strong = document.createElement("strong");
        strong.textContent = title;

        const p = document.createElement("p");
        p.textContent = formula;

        div.append(strong, p);

        $("formulaContent").appendChild(div);
    });

    $("hypothesisNull").textContent = result.h0;
    $("hypothesisAlternative").textContent = result.h1;

    $("resultsSection").classList.remove("hidden");

    requestAnimationFrame(() => {
        drawDistribution(result);
    });
};

const executeCalculation = () => {
    $("errorMessage").classList.add("hidden");

    try {
        const alpha = Number($("alpha").value);

        if (
            !Number.isFinite(alpha) ||
            !(alpha > 0 && alpha < 1)
        ) {
            throw new Error(
                "El nivel de significancia debe estar entre 0 y 1."
            );
        }

        clearExtraTables();

        let result;

        if (tipoActual === "varianza") {
            result = calculateVariance(alpha);

            hideExtraPanels();
            showSample(result.values);
        }

        if (tipoActual === "independencia") {
            result = calculateIndependence(alpha);

            hideExtraPanels();

            const headers = [
                "Categoría",
                ...result.columnNames,
                "Total"
            ];

            const observedRows = result.observed.map(
                (row, i) => [
                    result.rowNames[i],
                    ...row,
                    result.rowTotals[i]
                ]
            );

            observedRows.push([
                "Total",
                ...result.columnTotals,
                result.total
            ]);

            const expectedRows = result.expected.map(
                (row, i) => [
                    result.rowNames[i],
                    ...row.map(v => formato(v, 4))
                ]
            );

            const contributionRows = result.contributions.map(
                (row, i) => [
                    result.rowNames[i],
                    ...row.map(v => formato(v, 5))
                ]
            );

            showTables([
                {
                    title: "Frecuencias observadas",
                    headers,
                    rows: observedRows
                },
                {
                    title: "Frecuencias esperadas",
                    headers: [
                        "Categoría",
                        ...result.columnNames
                    ],
                    rows: expectedRows
                },
                {
                    title: "Contribuciones al estadístico",
                    headers: [
                        "Categoría",
                        ...result.columnNames
                    ],
                    rows: contributionRows
                }
            ]);
        }

        if (tipoActual === "bondad") {
            result = calculateGoodness(alpha);

            hideExtraPanels();

            const rows = result.observed.map(
                (value, i) => [
                    result.names[i],
                    value,
                    formato(result.expected[i]),
                    formato(result.contributions[i])
                ]
            );

            showTables([
                {
                    title: "Frecuencias observadas y esperadas",
                    headers: [
                        "Categoría",
                        "Observada",
                        "Esperada",
                        "Contribución"
                    ],
                    rows
                }
            ]);
        }

        ultimoResultado = result;

        updateResults(result);

        $("resultsSection").scrollIntoView({
            behavior: "smooth",
            block: "start"
        });

    } catch (error) {
        $("errorMessage").textContent = error.message;
        $("errorMessage").classList.remove("hidden");
    }
};

const updateObjective = () => {
    const title = $("objectiveTitle");
    const description = $("objectiveDescription");
    const h0 = $("hypothesisNull");
    const h1 = $("hypothesisAlternative");
    const assumption = $("assumptionText");
    const inputTitle = $("inputTitle");

    $("varianceFields").classList.toggle(
        "hidden",
        tipoActual !== "varianza"
    );

    $("independenceFields").classList.toggle(
        "hidden",
        tipoActual !== "independencia"
    );

    $("goodnessFields").classList.toggle(
        "hidden",
        tipoActual !== "bondad"
    );

    if (tipoActual === "varianza") {
        inputTitle.textContent = "Datos de la muestra";

        title.textContent =
            "¿Qué buscamos comprobar?";

        description.textContent =
            "Determinar si la varianza poblacional es diferente del valor propuesto mediante una muestra.";

        h0.textContent = "σ² = σ₀²";
        h1.textContent = "σ² ≠ σ₀²";

        assumption.textContent =
            "Se supone una población normal y observaciones independientes.";
    }

    if (tipoActual === "independencia") {
        inputTitle.textContent = "Tabla de contingencia";

        title.textContent =
            "¿Existe relación entre variables?";

        description.textContent =
            "Comprobar si dos variables categóricas presentan asociación estadística.";

        h0.textContent =
            "Las variables son independientes.";

        h1.textContent =
            "Las variables están relacionadas.";

        assumption.textContent =
            "Observaciones independientes y frecuencias esperadas adecuadas.";
    }

    if (tipoActual === "bondad") {
        inputTitle.textContent =
            "Frecuencias de las categorías";

        title.textContent =
            "¿Los datos siguen el modelo?";

        description.textContent =
            "Comparar las frecuencias observadas con las frecuencias que establece una distribución teórica.";

        h0.textContent =
            "Los datos siguen la distribución propuesta.";

        h1.textContent =
            "Los datos no siguen la distribución propuesta.";

        assumption.textContent =
            "Categorías mutuamente excluyentes y frecuencias esperadas adecuadas.";
    }

    $("resultsSection").classList.add("hidden");
    $("errorMessage").classList.add("hidden");

    hideExtraPanels();
    clearExtraTables();

    ultimoResultado = null;
};

document.querySelectorAll(".analysis-option").forEach(button => {
    button.addEventListener("click", () => {
        document.querySelectorAll(".analysis-option").forEach(
            option => option.classList.remove("active")
        );

        button.classList.add("active");

        tipoActual = button.dataset.type;

        updateObjective();
    });
});

$("calculateBtn").addEventListener(
    "click",
    executeCalculation
);

$("resetBtn").addEventListener("click", () => {
    $("varianceData").value = "8, 9, 10, 11, 12";
    $("hypVariance").value = "4";
    $("varianceAlternative").value = "two";

    $("independenceData").value =
        "40, 10\n15, 35";

    $("rowNames").value =
        "Individual, Grupal";

    $("columnNames").value =
        "Aprobó, Reprobó";

    $("observedGoodness").value =
        "35, 25, 20, 20";

    $("expectedGoodness").value =
        "25, 25, 25, 25";

    $("goodnessNames").value =
        "A, B, C, D";

    $("estimatedParameters").value = "0";

    $("alpha").value = "0.05";

    document.querySelectorAll(".analysis-option").forEach(
        option => option.classList.remove("active")
    );

    const defaultOption = document.querySelector(
        '[data-type="varianza"]'
    );

    if (defaultOption) {
        defaultOption.classList.add("active");
    }

    tipoActual = "varianza";

    updateObjective();
});

window.addEventListener("resize", () => {
    if (
        ultimoResultado &&
        !$("resultsSection").classList.contains("hidden")
    ) {
        drawDistribution(ultimoResultado);
    }
});

updateObjective();
