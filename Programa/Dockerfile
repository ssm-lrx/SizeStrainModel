FROM python:3.12-slim

# Create non-root user (UID 1000) as required by Hugging Face Spaces
RUN useradd -m -u 1000 user

WORKDIR /app

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PORT=7860 \
    HOME=/home/user \
    PATH="/home/user/.local/bin:${PATH}"

COPY --chown=user:user requirements.txt .
RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir -r requirements.txt

COPY --chown=user:user main.py ssm_core.py Instrumental_data.csv Experimental_data.csv ./
COPY --chown=user:user templates ./templates
COPY --chown=user:user static ./static

USER user

EXPOSE 7860

CMD ["sh", "-c", "gunicorn --workers 2 --threads 4 --preload --bind 0.0.0.0:${PORT} main:app"]
