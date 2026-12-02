import os
import re
import json
import uuid
import sqlite3
import logging


from datetime import datetime, timezone

logger = logging.getLogger("panabyss_logger")

MAPPING_DB_PATH = os.path.abspath("./sqlite")
MAPPING_DB_FILENAME = os.path.join(MAPPING_DB_PATH, "mapping_jobs.db")

# ============================================================
# SQLite mapping jobs
# ============================================================

def now_utc():

    return datetime.now(timezone.utc).replace(
        microsecond=0
    ).isoformat()


def get_mapping_connection():

    os.makedirs(MAPPING_DB_PATH, exist_ok=True)

    return sqlite3.connect(
        MAPPING_DB_FILENAME,
        timeout=30,
        check_same_thread=False
    )


def init_mapping_db():

    conn = get_mapping_connection()

    try:

        conn.execute("""
            CREATE TABLE IF NOT EXISTS mapping_jobs (

                job_id TEXT PRIMARY KEY,

                status TEXT NOT NULL,

                created_at DATETIME,

                updated_at DATETIME

            )
        """)

        conn.commit()

        logger.debug(
            f"Mapping database initialized at "
            f"{MAPPING_DB_FILENAME}"
        )

    finally:

        conn.close()


def create_mapping_job():

    job_id = str(uuid.uuid4())

    conn = get_mapping_connection()

    try:

        timestamp = now_utc()

        conn.execute("""
            INSERT INTO mapping_jobs
            (job_id, status, created_at, updated_at)

            VALUES (?, 'RUNNING', ?, ?)

        """, (
            job_id,
            timestamp,
            timestamp
        ))

        conn.commit()

        logger.info(
            f"Mapping job created: {job_id}"
        )

        return job_id

    except Exception:

        conn.rollback()

        logger.exception(
            "Unable to create mapping job"
        )

        raise

    finally:

        conn.close()


def request_mapping_cancellation(job_id):

    conn = get_mapping_connection()

    try:

        cursor = conn.execute("""
            UPDATE mapping_jobs

            SET status = 'CANCEL',
                updated_at = ?

            WHERE job_id = ?
            AND status = 'RUNNING'

        """, (
            now_utc(),
            job_id
        ))

        conn.commit()

        logger.info(
            f"Cancellation requested for mapping "
            f"{job_id}"
        )

        return cursor.rowcount > 0

    finally:

        conn.close()


def is_mapping_cancellation_requested(job_id):

    conn = get_mapping_connection()

    try:

        result = conn.execute("""
            SELECT status

            FROM mapping_jobs

            WHERE job_id = ?

        """, (job_id,)).fetchone()

        return (
            result is not None
            and result[0] == "CANCEL"
        )

    finally:

        conn.close()


def update_mapping_job_status(job_id, status):

    conn = get_mapping_connection()

    try:

        conn.execute("""
            UPDATE mapping_jobs

            SET status = ?,
                updated_at = ?

            WHERE job_id = ?

        """, (
            status,
            now_utc(),
            job_id
        ))

        conn.commit()

        logger.info(
            f"Mapping job {job_id} "
            f"updated to {status}"
        )

    finally:

        conn.close()


def get_mapping_job_status(job_id):

    conn = get_mapping_connection()

    try:

        result = conn.execute("""
            SELECT status

            FROM mapping_jobs

            WHERE job_id = ?

        """, (job_id,)).fetchone()

        return result[0] if result else None

    finally:

        conn.close()


# Initialize database
init_mapping_db()