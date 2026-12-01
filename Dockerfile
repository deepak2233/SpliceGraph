FROM python:3.12-slim-bookworm AS build
WORKDIR /build
COPY pyproject.toml constraints.txt ./
COPY splicegraph/ ./splicegraph/
RUN python -m pip wheel --no-cache-dir --constraint constraints.txt --wheel-dir /wheels .

FROM python:3.12-slim-bookworm AS runtime
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
WORKDIR /app
COPY --from=build /wheels /wheels
RUN python -m pip install --no-cache-dir --no-index --find-links=/wheels splicegraph-workbench &&     groupadd -g 10001 splicegraph &&     useradd -r -u 10001 -g splicegraph -m splicegraph &&     rm -rf /wheels
COPY --chown=splicegraph:splicegraph data/ /app/data/
USER splicegraph
EXPOSE 8080
CMD ["splicegraph","serve","--host","0.0.0.0","--port","8080"]
