"""Optional shared-password gate for the hosted browser.

Set APP_PASSWORD (e.g. in the Posit Connect "Vars" settings) and every request, including the
Shiny websocket and the static assets, needs a signed cookie that the password form hands out.
Without APP_PASSWORD the app behaves exactly as before (local runs, the Windows package).

The cookie is HMAC-signed with a key derived from the password and lasts 30 days, so changing the
password logs everybody out. Nothing is stored server side.
"""

from __future__ import annotations

import asyncio
import hashlib
import hmac
import html
import os
import time
from urllib.parse import parse_qs

import shiny

MAX_AGE = 30 * 24 * 3600
FIELD = "app_password"
MAX_FORM_BYTES = 4096


class App(shiny.App):
    """shiny.App with a password check in front of it (only active when APP_PASSWORD is set)."""

    def __init__(self, *args, cookie_name: str, title: str, **kwargs):
        super().__init__(*args, **kwargs)
        self._gate_password = os.environ.get("APP_PASSWORD", "")
        self._gate_cookie = cookie_name
        self._gate_title = title
        self._gate_key = hashlib.sha256(b"password-gate|" + self._gate_password.encode()).digest()

    # ---- tokens -------------------------------------------------------------------------------
    def _sign(self, expires: int) -> str:
        msg = f"{self._gate_cookie}|{expires}".encode()
        return f"{expires}.{hmac.new(self._gate_key, msg, hashlib.sha256).hexdigest()}"

    def _token_ok(self, token: str) -> bool:
        expires, _, _ = token.partition(".")
        if not expires.isdigit() or int(expires) < time.time():
            return False
        return hmac.compare_digest(token, self._sign(int(expires)))

    def _authorised(self, scope) -> bool:
        for name, value in scope.get("headers", []):
            if name == b"cookie":
                for part in value.decode("latin-1").split(";"):
                    key, _, val = part.strip().partition("=")
                    if key == self._gate_cookie and self._token_ok(val):
                        return True
        return False

    # ---- responses ----------------------------------------------------------------------------
    def _page(self, error: str = "") -> bytes:
        title = html.escape(self._gate_title)
        err = f'<p class="err">{html.escape(error)}</p>' if error else ""
        return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><meta name="robots" content="noindex">
<title>{title}</title><style>
body{{font-family:system-ui,sans-serif;background:#f4f5f7;margin:0;display:grid;place-items:center;min-height:100vh}}
form{{background:#fff;padding:2rem 2.25rem;border-radius:10px;box-shadow:0 2px 12px rgba(0,0,0,.08);width:min(22rem,90vw)}}
h1{{font-size:1.15rem;margin:0 0 .4rem}}p{{color:#555;font-size:.9rem;margin:.2rem 0 1rem}}
input{{width:100%;box-sizing:border-box;padding:.55rem .7rem;font-size:1rem;border:1px solid #bbb;border-radius:6px}}
button{{margin-top:.9rem;width:100%;padding:.55rem;font-size:1rem;border:0;border-radius:6px;background:#2a6f4e;color:#fff;cursor:pointer}}
.err{{color:#b3261e}}</style></head><body>
<form method="post"><h1>{title}</h1><p>This browser is not public yet. Enter the password you were given.</p>{err}
<input type="password" name="{FIELD}" autocomplete="current-password" autofocus required aria-label="Password">
<button type="submit">Open</button></form></body></html>""".encode()

    async def _send_html(self, send, body: bytes, status: int = 200, extra=()):
        headers = [(b"content-type", b"text/html; charset=utf-8"),
                   (b"cache-control", b"no-store"),
                   (b"x-robots-tag", b"noindex"),
                   (b"content-length", str(len(body)).encode()), *extra]
        await send({"type": "http.response.start", "status": status, "headers": headers})
        await send({"type": "http.response.body", "body": body})

    async def _read_form(self, receive) -> dict:
        body, more = b"", True
        while more and len(body) <= MAX_FORM_BYTES:
            msg = await receive()
            body += msg.get("body", b"")
            more = msg.get("more_body", False)
        return parse_qs(body[:MAX_FORM_BYTES].decode("utf-8", "replace"))

    def _secure(self, scope) -> bool:
        if scope.get("scheme") == "https":
            return True
        return any(k == b"x-forwarded-proto" and v.split(b",")[0].strip() == b"https"
                   for k, v in scope.get("headers", []))

    # ---- ASGI ---------------------------------------------------------------------------------
    async def __call__(self, scope, receive, send):
        if not self._gate_password or scope["type"] not in ("http", "websocket") or self._authorised(scope):
            return await super().__call__(scope, receive, send)

        if scope["type"] == "websocket":
            await receive()  # websocket.connect
            await send({"type": "websocket.close", "code": 4401})
            return

        is_form = any(k == b"content-type" and v.startswith(b"application/x-www-form-urlencoded")
                      for k, v in scope.get("headers", []))
        if scope["method"] == "POST" and is_form:
            given = (await self._read_form(receive)).get(FIELD, [""])[0]
            if hmac.compare_digest(given.encode(), self._gate_password.encode()):
                cookie = f"{self._gate_cookie}={self._sign(int(time.time()) + MAX_AGE)}; Max-Age={MAX_AGE}; " \
                         f"HttpOnly; SameSite=Lax" + ("; Secure" if self._secure(scope) else "")
                # reload the same URL as a GET (no need to know the proxy's path prefix)
                body = b"<!doctype html><meta charset=utf-8><meta http-equiv=refresh content=0>" \
                       b"<script>location.replace(location.href)</script>"
                await self._send_html(send, body, extra=[(b"set-cookie", cookie.encode())])
                return
            await asyncio.sleep(1.0)  # slows down guessing
            await self._send_html(send, self._page("That password is not right."))
            return

        await self._send_html(send, self._page())
